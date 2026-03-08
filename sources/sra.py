import time
import threading
from typing import List
from pathlib import Path
from Bio import Entrez
from concurrent.futures import ThreadPoolExecutor, as_completed
from ..core.fuzzy import build_aliased_query

MAX_WORKERS = 8
entrez_lock = threading.Lock()

def search_sra(compound: str, email: str, organism: str, tissue_type: List[str]) -> List[dict]:
    """
    Thread-safe Entrez query for a specific compound in the SRA (Sequence Read Archive) database.
    Returns a list of SRA run details mapping to raw RNA-Seq fastq accessions.
    """
    Entrez.email = email
    
    # Restrict to user-defined species and tissues dynamically 
    tissue_conditions = [f'"{t}"[All Fields]' for t in tissue_type]
    CELL_CONTEXT = f'({" OR ".join(tissue_conditions)})'
    
    compound_query = build_aliased_query(compound)
    query = f'{compound_query} AND "{organism}"[Organism] AND "transcriptomic"[Source] AND "RNA-Seq"[Strategy] AND {CELL_CONTEXT}'
    
    with entrez_lock:
        time.sleep(0.35)
        try:
            handle = Entrez.esearch(db="sra", term=query, retmax=50)
            record = Entrez.read(handle)
            handle.close()
            id_list = record.get("IdList", [])
            if not id_list:
                return []
            
            time.sleep(0.35)
            summary_handle = Entrez.esummary(db="sra", id=",".join(id_list))
            summaries = Entrez.read(summary_handle)
            summary_handle.close()
            
            runs = []
            for s in summaries:
                # ESummary for SRA returns complex nested XML tags in 'ExpXml'
                # We extract the main Run accession (e.g. SRRxxxxxx) for SRA Toolkit downloading
                exp_xml = s.get("ExpXml", "")
                if "Run acc=" in exp_xml:
                    # Quick string parse to pull the SRR accession
                    parts = exp_xml.split('Run acc="')
                    if len(parts) > 1:
                        acc = parts[1].split('"')[0]
                        runs.append(acc)
            return list(set(runs))
            
        except Exception as e:
            print(f"  [ERROR] SRA search failed for '{compound}': {e}")
            return []

def process_single_compound(compound: str, output_dir: Path, email: str, organism: str, tissue_type: List[str]):
    run_accessions = search_sra(compound, email, organism, tissue_type)
    if not run_accessions:
        return compound, 0
        
    safe_name = "".join([c if c.isalnum() else "_" for c in compound])
    compound_dir = output_dir / safe_name
    compound_dir.mkdir(parents=True, exist_ok=True)
    
    # Save a runlist text file that can be fed directly into NCBI's 'fasterq-dump' toolkit
    runlist_path = compound_dir / f"{safe_name}_sra_runlist.txt"
    with open(runlist_path, 'w') as f:
        for acc in run_accessions:
            f.write(f"{acc}\n")
            
    return compound, len(run_accessions)

def download_sra(compounds: List[str], output_dir: Path, email: str, organism: str, tissue_type: List[str]):
    """
    Main entry point to execute parallel SRA searches.
    NOTE: SRA files are hundreds of GBs. We download the RunList, which the user
    can then pass to the NCBI SRA Toolkit (`prefetch` and `fasterq-dump`).
    """
    total_found = 0
    start_time = time.time()
    
    print("Warning: RNA-Seq FASTQ files are extremely large. Generating SRA Toolkit RunLists instead of direct downloading.")
    
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        future_to_comp = {executor.submit(process_single_compound, c, output_dir, email, organism, tissue_type): c for c in compounds}
        for i, future in enumerate(as_completed(future_to_comp)):
            compound = future_to_comp[future]
            try:
                comp, found = future.result()
                total_found += found
                print(f"[SRA] [{i+1}/{len(compounds)}] {comp} | Found {found} RNA-Seq runs")
            except Exception as exc:
                print(f"[SRA] [{i+1}/{len(compounds)}] {compound} Exception: {exc}")

    elapsed = time.time() - start_time
    print(f"\nSRA Finished: Generated RunLists for {total_found} RNA-Seq experiments.")
    print(f"Time elapsed: {elapsed:.2f} seconds")
    print(f"To download the data, install SRA Toolkit and run: 'prefetch --option-file <runlist.txt>'")
