import time
import ftplib
from typing import List
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import get_base_compound

MAX_WORKERS = 4
FTP_HOST = "ftp.biosciencedbc.jp"
FTP_BASE_DIR = "/archive/open-tggates/LATEST/"

def download_file_ftp(ftp, remote_path: str, local_path: Path):
    """Downloads a single file from the FTP server via binary transfer."""
    if local_path.exists() and local_path.stat().st_size > 0:
        return True, "Already downloaded"
        
    try:
        with open(local_path, 'wb') as f:
            ftp.retrbinary(f"RETR {remote_path}", f.write)
        return True, "Success"
    except Exception as e:
        if local_path.exists():
            local_path.unlink() # Delete partial file
        return False, str(e)

def process_tggates_compound(compound: str, output_dir: Path, organism: str, tissue_type: List[str]):
    """Checks the TG-GATEs FTP for the compound and downloads its ZIP."""
    # TG-GATEs often uses lower-case formatting for compounds (e.g. "Abiraterone" -> "abiraterone")
    safe_comp = "".join([c if c.isalnum() else "_" for c in compound]).lower()
    
    # Translate configurations to TG-GATEs specific directory structure
    ftp_org = "Human" if "sapiens" in organism.lower() else "Rat"
    
    # TG-GATEs only provides Rat Kidney and Rat/Human Liver
    ftp_tissue = "Kidney" if any("kidney" in t.lower() for t in tissue_type) else "Liver" # Default to Liver if not Kidney
    ftp_model = "in_vitro" if ftp_org == "Human" else "in_vivo" # Humans are in_vitro only in OpenTox
    
    # E.g. /archive/open-tggates/LATEST/Rat/in_vivo/Liver/
    if ftp_org == "Human":
        full_base_dir = f"{FTP_BASE_DIR}{ftp_org}/{ftp_model}/"
    else:
        full_base_dir = f"{FTP_BASE_DIR}{ftp_org}/{ftp_model}/{ftp_tissue}/"
    
    # Attempt connecting to the server
    try:
        ftp = ftplib.FTP(FTP_HOST)
        ftp.login()
        ftp.cwd(full_base_dir)
        
        # Get all subdirectories in the target tissue folder
        available_dirs = [d.lower() for d in ftp.nlst()]
        
        # NLP Translation: Identify the literal compound and the desalted base
        strict_tgt = safe_comp
        base_tgt = "".join([c if c.isalnum() else "_" for c in get_base_compound(compound)]).lower()
        
        # Fuzzy Substring Matcher
        matched_dir = None
        for ftp_d in available_dirs:
            # 1. Exact match checking
            if strict_tgt == ftp_d or base_tgt == ftp_d:
                matched_dir = ftp_d
                break
            # 2. Substring matching (e.g. FTP has 'diclofenac', user provided 'diclofenacsodium')
            # Check if the FTP base is entirely inside the user's string
            if ftp_d in strict_tgt and len(ftp_d) > 4: 
                matched_dir = ftp_d
                break
            # 3. Substring matching reverse (e.g. FTP has '1 4-butanediol', user gave 'butanediol')
            if base_tgt in ftp_d and len(base_tgt) > 4:
                matched_dir = ftp_d
                break
                
        if not matched_dir:
            ftp.quit()
            return compound, False, "Not found in TG-GATEs"
            
        # Navigate strictly into the fuzzily matched directory
        ftp.cwd(matched_dir)
        
        # Look for CEL zip
        files = ftp.nlst()
        zip_files = [f for f in files if f.endswith('.zip')]
        if not zip_files:
            ftp.quit()
            return compound, False, "No ZIP payload found"
            
        target_zip = zip_files[0]
        
        comp_dir = output_dir / compound
        comp_dir.mkdir(parents=True, exist_ok=True)
        local_zip = comp_dir / target_zip
        
        success, msg = download_file_ftp(ftp, target_zip, local_zip)
        ftp.quit()
        
        return compound, success, msg
        
    except Exception as e:
        return compound, False, f"FTP Error: {e}"

def download_tggates(compounds: List[str], output_dir: Path, organism: str, tissue_type: List[str]):
    """Main entry point to execute parallel TG-GATEs downloads."""
    total_downloaded = 0
    total_found = 0
    start_time = time.time()
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_tggates_compound, c, output_dir, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, success, msg = future.result()
                if success:
                    total_found += 1
                    if msg == 'Success':
                        total_downloaded += 1
                
                status_str = "Downloaded" if msg == "Success" else msg
                print(f"[TG-GATEs] [{i+1}/{len(compounds)}] {comp} | {status_str}")
            except Exception as exc:
                print(f"[TG-GATEs] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nTG-GATEs Finished: Found {total_found} compounds, freshly downloaded {total_downloaded}")
    print(f"Time elapsed: {elapsed:.2f} seconds")
