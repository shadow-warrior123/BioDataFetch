import time
import requests
from typing import List
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import get_base_compound

MAX_WORKERS = 8

def search_arrayexpress(compound: str, organism: str, tissue_type: List[str]) -> List[str]:
    """
    Queries the EMBL-EBI BioStudies/ArrayExpress API for a specific compound.
    Returns a list of ArrayExpress Accession numbers (e.g., E-MTAB-xxxx).
    """
    # BioStudies API endpoint for ArrayExpress collections
    # We query using the base compound (e.g. "Diclofenac") to capture salted variations automatically
    base = get_base_compound(compound)
    org_url = organism.replace(" ", "%20")
    url = f"https://www.ebi.ac.uk/biostudies/api/v1/search?query={base}&collections=ArrayExpress&organism={org_url}"
    
    try:
        response = requests.get(url, timeout=15)
        if response.status_code == 200:
            data = response.json()
            accessions = []
            if 'hits' in data:
                for hit in data['hits']:
                    # Re-verify the tissue context because API fuzzy matches
                    title = hit.get('title', '').lower()
                    has_tissue = any(t.lower() in title for t in tissue_type)
                    
                    if not has_tissue:
                        continue
                        
                    acc = hit.get('accession', '')
                    if acc.startswith('E-'): # Standard ArrayExpress format
                        accessions.append(acc)
            return accessions
        return []
    except Exception as e:
        print(f"  [ERROR] ArrayExpress search failed for '{compound}': {e}")
        return []

def download_ae_sdrf(accession: str, save_dir: Path):
    """
    Downloads the SDRF (Sample and Data Relationship Format) metadata file.
    This file contains the FTP links to the raw data files for the experiment.
    """
    # Structure: ftp://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/MTAB/E-MTAB-xxxx/E-MTAB-xxxx.sdrf.txt
    parts = accession.split('-')
    if len(parts) >= 3:
        folder = parts[1] # e.g., 'MTAB'
    else:
        folder = parts[0]
        
    url = f"https://www.ebi.ac.uk/biostudies/files/{accession}/{accession}.sdrf.txt"
    save_path = save_dir / f"{accession}.sdrf.txt"
    
    if save_path.exists():
        return True, "Already downloaded"

    try:
        response = requests.get(url, stream=True, timeout=30)
        if response.status_code == 200:
            with open(save_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=65536):
                    f.write(chunk)
            return True, "Success"
        elif response.status_code == 404:
            return False, "404 Not Found"
        else:
            return False, f"HTTP {response.status_code}"
    except requests.exceptions.RequestException as e:
        return False, f"Network Error: {e}"

def process_single_compound(compound: str, output_dir: Path, organism: str, tissue_type: List[str]):
    accessions = search_arrayexpress(compound, organism, tissue_type)
    if not accessions:
        return compound, [], 0
        
    safe_name = "".join([c if c.isalnum() else "_" for c in compound])
    compound_dir = output_dir / safe_name
    compound_dir.mkdir(parents=True, exist_ok=True)
    
    success_count = 0
    results = []
    
    for acc in accessions:
        success, msg = download_ae_sdrf(acc, compound_dir)
        if success and msg == "Success":
            success_count += 1
        results.append((acc, msg))
        
    return compound, results, success_count

def download_arrayexpress(compounds: List[str], output_dir: Path, organism: str, tissue_type: List[str]):
    """Main entry point to execute parallel ArrayExpress downloads."""
    total_found = 0
    total_downloaded = 0
    start_time = time.time()
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_single_compound, c, output_dir, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, results, downloaded = future.result()
                total_downloaded += downloaded
                total_found += len(results)
                print(f"[ArrayExpress] [{i+1}/{len(compounds)}] {comp} | Found {len(results)} | Downloaded {downloaded}")
            except Exception as exc:
                print(f"[ArrayExpress] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nArrayExpress Finished: Found {total_found} experiments, Downloaded SDRF metadata for {total_downloaded}")
    print(f"Time elapsed: {elapsed:.2f} seconds")
