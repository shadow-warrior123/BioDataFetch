import time
import requests
from typing import List
from pathlib import Path

# Broad Institute LINCS L1000 API via clue.io (Public accessible metadata/data API)
# The actual LINCS L1000 level 3-5 data is very large (GCTX format).
# Using the standard GEO supplementary links or clue.io API is required.

LINCS_GEO_ACCESSION = "GSE92742" # Phase 1 L1000

def download_lincs(compounds: List[str], output_dir: Path):
    """
    Stubs out the LINCS L1000 downloader. 
    LINCS L1000 Level 5 (Moderated Z-Scores) are typically downloaded as a massive single GCTX file 
    from GEO (GSE92742 or GSE70138) rather than separated by compound.
    """
    print(f"[LINCS L1000] Warning: LINCS data is distributed as a monolithic 50GB+ GCTX file.")
    print(f"[LINCS L1000] It is not efficient to download it per-compound.")
    print(f"[LINCS L1000] Fetching the master dataset metadata...")
    
    start_time = time.time()
    
    # In a full implementation, you would download the Level 5 .gctx file
    # Example GEO supplemental file URL:
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/{LINCS_GEO_ACCESSION}/suppl/{LINCS_GEO_ACCESSION}_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx.gz"
    
    # We will just print the instructions for now, as downloading 50GB automatically might break users' machines
    print(f"\nTo get LINCS L1000 data for {len(compounds)} compounds, you should download the Level 5 ModZ file:")
    print(f"URL: {url}")
    print(f"This file contains the signatures for all compounds. You must parse it using the `cmapPy` library.")
    print(f"Target Directory: {output_dir.absolute()}\n")
    
    elapsed = time.time() - start_time
    print(f"LINCS Module Finished in {elapsed:.2f} seconds.")
