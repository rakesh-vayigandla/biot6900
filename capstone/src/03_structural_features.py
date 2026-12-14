#!/usr/bin/env python3
"""Per-residue structural features for each drug target.

Residue mapping was validated two independent ways (see README): the known resistance
motif must match, and for the drug-bound structures the residues lining the drug must be
the known resistance-determining region. rpoB in 5UH6 carries a +6 offset; getting this
wrong would compute every rifampicin feature on the wrong residue, silently.

Output is keyed by (GENE, AMINO_ACID_NUMBER) in CRyPTIC gene numbering, so it joins
directly to the mutation table.
"""
import os, subprocess, shutil, tempfile, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.PDB.SASA import ShrakeRupley

HERE = os.path.dirname(os.path.abspath(__file__))
STR_ = os.path.join(HERE, "..", "data", "structures")
RES  = os.path.join(HERE, "..", "results")
os.makedirs(RES, exist_ok=True)

# gene -> (pdb id, chain, offset added to CRyPTIC number to reach PDB number, ligand)
# inhA is the decisive control. It is the SECOND isoniazid gene, and unlike katG it is a
# direct binding target: katG activates the prodrug, and the activated INH-NAD adduct then
# binds and inhibits InhA. 1ZID has that exact adduct bound (ligand ZID). So within one
# drug we have one activator and one binding target, and the mechanism hypothesis makes
# opposite predictions for them. Offset 0 confirmed against the known resistance positions
# I21, S94, I95 and I194. Note the offset must be derived against the numbering Biopython
# reports (mmCIF auth_seq_id), not label_seq_id, which differs by one in this entry.
TARGETS = {
    "katG": ("1SJ2", "A",  0,  "HEM", "heme; isoniazid is a prodrug ACTIVATED here"),
    "inhA": ("1ZID", "A",  0,  "ZID", "isonicotinic-acyl-NADH adduct: activated isoniazid, BOUND"),
    "rpoB": ("5UH6", "C",  6,  "RFP", "rifampicin, bound"),
    "gyrA": ("5BS8", "A",  0,  "MFX", "moxifloxacin, bound"),
}
M3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
      'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
      'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
# Tien et al. 2013, theoretical maximum accessible surface area (A^2)
MAXASA = {'A':129,'R':274,'N':195,'D':193,'C':167,'Q':225,'E':223,'G':104,'H':224,'I':197,
          'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,'T':172,'W':285,'Y':263,'V':174}

class ChainOnly(Select):
    def __init__(self, cid): self.cid = cid
    def accept_chain(self, c): return c.id == self.cid
    def accept_residue(self, r): return r.id[0] == " "

def run_fpocket(pdb_path):
    """Return {pdb_residue_number: (pocket_rank, druggability)}; empty if unavailable.

    fpocket is a C program that segfaults when its working path contains non-ASCII
    characters, which this repository's path does (a Unicode apostrophe in the user
    directory). So the input is copied to an ASCII-safe temporary directory, fpocket is
    run there, and the results are parsed before cleanup. Without this the call returns
    -11 and every pocket feature is silently NaN.
    """
    if not shutil.which("fpocket"):
        print("    fpocket not on PATH; pocket features will be NaN")
        return {}
    tmp = tempfile.mkdtemp(prefix="fpocket_")
    try:
        local = os.path.join(tmp, os.path.basename(pdb_path))
        shutil.copy(pdb_path, local)
        r = subprocess.run(["fpocket", "-f", local], capture_output=True, text=True, timeout=1800)
        if r.returncode != 0:
            print(f"    fpocket returned {r.returncode}; pocket features will be NaN")
            return {}
        out = local.replace(".pdb", "_out")
        info = os.path.join(out, os.path.basename(out).replace("_out", "") + "_info.txt")
        drug, cur = {}, None
        if os.path.exists(info):
            for line in open(info):
                t = line.strip()
                if t.startswith("Pocket"):
                    cur = int(t.split()[1])
                elif "Druggability Score" in t and cur is not None:
                    drug[cur] = float(t.split(":")[1])
        res2pocket = {}
        pdir = os.path.join(out, "pockets")
        if os.path.isdir(pdir):
            for fn in os.listdir(pdir):
                if not fn.endswith("_atm.pdb"):
                    continue
                rank = int(fn.split("pocket")[1].split("_")[0]) + 1
                for line in open(os.path.join(pdir, fn)):
                    if line.startswith(("ATOM", "HETATM")):
                        try:
                            rnum = int(line[22:26])
                        except ValueError:
                            continue
                        prev = res2pocket.get(rnum)
                        if prev is None or rank < prev[0]:
                            res2pocket[rnum] = (rank, drug.get(rank, np.nan))
        return res2pocket
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

def main():
    parser = MMCIFParser(QUIET=True)
    sr = ShrakeRupley()
    rows = []
    for gene, (pdb, chain, offset, lig, why) in TARGETS.items():
        print(f"\n{gene}: {pdb} chain {chain}, offset {offset:+d}, ligand {lig} ({why})")
        model = parser.get_structure(pdb, os.path.join(STR_, f"{pdb}.cif"))[0]

        # SASA in the FULL biological assembly, not the isolated chain: burial in context
        # is what determines accessibility in vivo.
        sr.compute(model, level="R")

        ligand_atoms = [a for ch in model for r in ch
                        if r.get_resname() == lig for a in r]
        if not ligand_atoms:
            print(f"    WARNING: ligand {lig} not found")
        lig_xyz = np.array([a.coord for a in ligand_atoms]) if ligand_atoms else None

        # fpocket runs on the isolated target chain
        io = PDBIO(); io.set_structure(model)
        chain_pdb = os.path.join(STR_, f"{pdb}_{chain}.pdb")
        io.save(chain_pdb, ChainOnly(chain))
        pockets = run_fpocket(chain_pdb)
        print(f"    fpocket: {len(pockets)} residues assigned to pockets")

        ch = model[chain]
        n = 0
        for r in ch:
            if r.id[0] != " ": continue
            aa = M3.get(r.get_resname())
            if aa is None: continue
            pdbnum = r.id[1]
            cryptic_num = pdbnum - offset          # back to CRyPTIC gene numbering
            if lig_xyz is not None:
                d = float(np.min(np.linalg.norm(
                    np.array([a.coord for a in r])[:, None, :] - lig_xyz[None, :, :], axis=-1)))
            else:
                d = np.nan
            rsa = r.sasa / MAXASA[aa] if aa in MAXASA else np.nan
            prank, pdrug = pockets.get(pdbnum, (np.nan, np.nan))
            rows.append(dict(GENE=gene, AMINO_ACID_NUMBER=cryptic_num, pdb_resnum=pdbnum,
                             wt_aa=aa, dist_to_drug=d, sasa=r.sasa, rsa=rsa,
                             pocket_rank=prank, pocket_druggability=pdrug,
                             pdb_id=pdb, chain=chain, ligand=lig))
            n += 1
        print(f"    {n} residues featurised")

    df = pd.DataFrame(rows)
    out = os.path.join(RES, "structural_features.csv")
    df.to_csv(out, index=False)
    print(f"\nwrote {out}  ({len(df):,} residues)")
    print(df.groupby("GENE").agg(
        residues=("AMINO_ACID_NUMBER", "size"),
        min_dist=("dist_to_drug", "min"),
        median_dist=("dist_to_drug", "median"),
        in_pocket=("pocket_rank", lambda s: int(s.notna().sum()))).to_string())

    # sanity: the canonical resistance residues should sit close to the drug
    print("\nsanity check, canonical resistance residues:")
    for g, num, lab in [("katG",315,"S315T"), ("katG",463,"R463L (lineage marker)"),
                        ("inhA",21,"I21V"), ("inhA",94,"S94A"), ("inhA",194,"I194T"),
                        ("rpoB",450,"S450L"), ("rpoB",445,"H445D"),
                        ("gyrA",90,"A90V"), ("gyrA",94,"D94G")]:
        m = df[(df.GENE==g) & (df.AMINO_ACID_NUMBER==num)]
        if len(m):
            r = m.iloc[0]
            print(f"  {g} {r.wt_aa}{num:<4} {lab:24} dist_to_drug={r.dist_to_drug:6.2f} A  "
                  f"rsa={r.rsa:.2f}  pocket={r.pocket_rank}")

if __name__ == "__main__":
    main()
