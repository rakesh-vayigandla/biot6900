#!/usr/bin/env python3
"""Download every input this project needs. Idempotent: skips files already present.

Sources (all open access, verified 2026-12-12, no login or data-use agreement):
  CRyPTIC compendium   ftp.ebi.ac.uk/pub/databases/cryptic/   (PLOS Biology, PMC9363010)
  RCSB PDB             files.rcsb.org
"""
import os, sys, ssl, urllib.request

# macOS framework Python ships without a usable CA bundle for urllib, so HTTPS fails with
# CERTIFICATE_VERIFY_FAILED unless "Install Certificates.command" has been run. certifi is
# already a dependency, so use its bundle when present and fall back to the system default.
try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

HERE = os.path.dirname(os.path.abspath(__file__))
RAW  = os.path.join(HERE, "..", "data", "raw")
STR_ = os.path.join(HERE, "..", "data", "structures")

CRYPTIC = "https://ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022"
REUSE   = f"{CRYPTIC}/reuse"
TABLES  = f"{CRYPTIC}/reproducibility/data_tables/cryptic-analysis-group"

FILES = [
    # (url, destination dir, filename, approx size for the progress line)
    (f"{REUSE}/CRyPTIC_reuse_table_20240917.csv", RAW, "CRyPTIC_reuse_table_20240917.csv", "5 MB"),
    (f"{TABLES}/PREDICTIONS.csv.gz",              RAW, "PREDICTIONS.csv.gz",               "29 MB"),
    (f"{TABLES}/DRUG_CODES.csv",                  RAW, "DRUG_CODES.csv",                   "1 KB"),
    (f"{TABLES}/MUTATIONS_GPI.csv.gz",            RAW, "MUTATIONS_GPI.csv.gz",             "261 MB"),
]

# Experimental structures. Each is M. tuberculosis; 4B6C was rejected as M. smegmatis.
PDB = {
    "1SJ2": "katG catalase-peroxidase, heme bound (isoniazid prodrug activation)",
    "5UH6": "M. tuberculosis transcription initiation complex (contains rpoB, rifampicin target)",
    "5BS8": "M. tuberculosis topoisomerase II / gyrase (fluoroquinolone target)",
    "1ZID": "InhA enoyl-ACP reductase with the isonicotinic-acyl-NADH adduct bound "
            "(the real target of ACTIVATED isoniazid)",
    "3PL1": "pncA pyrazinamidase (optional fifth target, not pursued)",
}

def fetch(url, dest_dir, name, note=""):
    os.makedirs(dest_dir, exist_ok=True)
    path = os.path.join(dest_dir, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(f"  have {name} ({os.path.getsize(path)/1e6:.1f} MB)")
        return path
    print(f"  downloading {name} {note} ...", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib (academic coursework)"})
    with urllib.request.urlopen(req, timeout=600, context=SSL_CTX) as r, open(path, "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    print(f"  got  {name} ({os.path.getsize(path)/1e6:.1f} MB)")
    return path

def main():
    print("CRyPTIC tables")
    for url, d, name, size in FILES:
        fetch(url, d, name, f"({size})")
    print("\nPDB structures")
    for pdb, desc in PDB.items():
        fetch(f"https://files.rcsb.org/download/{pdb}.cif", STR_, f"{pdb}.cif", f"- {desc}")
    print("\nall inputs present")

if __name__ == "__main__":
    sys.exit(main())
