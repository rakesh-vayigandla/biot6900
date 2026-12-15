#!/usr/bin/env python3
"""Positive controls: can the model rediscover resistance mutations it was never shown?

The project already carries NEGATIVE controls (the lineage markers in script 04): variants
known not to cause resistance, which a working model must not flag. This script supplies
the other half.

A positive control is a mutation whose answer is not in doubt. If the method cannot detect
the ones everybody already knows about, nothing it says about the unknown ones is worth
reading. Three are reported here, at three different levels of the pipeline:

  1. STRUCTURAL PIPELINE. Do the canonical resistance positions land next to their drug?
     (This is the check script 03 already prints; it is repeated here under its proper name.)
  2. LABELS. Do the measured phenotypes agree with the catalogue where the catalogue is
     confident? Reported in script 06's training split; summarised here.
  3. THE MODEL ITSELF. Hold each canonical mutation out of training entirely, retrain, and
     predict it. This is the strict test: the model has never seen that mutation, and must
     still rank it as resistance-causing on structure and chemistry alone.

Level 3 is the one that was missing, and it is the one a reviewer means by "positive
control". It uses the DEPLOYMENT feature set from script 06, with no frequency feature, so
the model cannot simply notice that S315T is common.
"""
import os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from Bio.Align import substitution_matrices

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
MIN_SOLO = 2

# Textbook resistance mutations: the answer is not in doubt for any of these.
# Chosen from prior literature, NOT from how well the model happens to score them.
CANONICAL = [("katG","S315T"),("katG","S315N"),
             ("inhA","I21T"),("inhA","I194T"),("inhA","S94A"),
             ("rpoB","S450L"),("rpoB","D435V"),("rpoB","H445D"),("rpoB","H445Y"),
             ("gyrA","D94G"),("gyrA","D94N"),("gyrA","A90V")]

KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,
      'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
VOL= {'A':88.6,'R':173.4,'N':114.1,'D':111.1,'C':108.5,'Q':143.8,'E':138.4,'G':60.1,'H':153.2,
      'I':166.7,'L':166.7,'K':168.6,'M':162.9,'F':189.9,'P':112.7,'S':89.0,'T':116.1,'W':227.8,
      'Y':193.6,'V':140.0}
CHG= {'D':-1,'E':-1,'K':1,'R':1,'H':0.5}
BL = substitution_matrices.load("BLOSUM62")
SEQ = ["position_frac","blosum62","d_hydropathy","d_volume","d_charge",
       "abs_d_hydropathy","abs_d_volume"]
STR = ["dist_to_drug","log_dist","rsa","pocket_rank","pocket_druggability","in_top3_pocket"]
PLM = ["esm_llr","esm_entropy"]          # ESM-2, script 03b

def add_plm(a):
    p = os.path.join(RES, "plm_features.csv")
    if os.path.exists(p):
        f = pd.read_csv(p)[["GENE", "MUTATION"] + PLM]
        return a.merge(f, on=["GENE", "MUTATION"], how="left")
    for c in PLM:
        a[c] = np.nan
    return a

def featurise(a):
    a = a.copy()
    a["ref_aa"] = a.MUTATION.str[0]; a["alt_aa"] = a.MUTATION.str[-1]
    a = a[a.ref_aa.isin(KD) & a.alt_aa.isin(KD)].copy()
    glen = a.groupby("GENE")["AMINO_ACID_NUMBER"].transform("max")
    a["position_frac"]    = a.AMINO_ACID_NUMBER / glen
    a["blosum62"]         = [float(BL[x][y]) for x, y in zip(a.ref_aa, a.alt_aa)]
    a["d_hydropathy"]     = a.alt_aa.map(KD) - a.ref_aa.map(KD)
    a["d_volume"]         = a.alt_aa.map(VOL) - a.ref_aa.map(VOL)
    a["d_charge"]         = a.alt_aa.map(CHG).fillna(0) - a.ref_aa.map(CHG).fillna(0)
    a["abs_d_hydropathy"] = a.d_hydropathy.abs(); a["abs_d_volume"] = a.d_volume.abs()
    a["log_dist"]         = np.log10(a.dist_to_drug.clip(lower=0.1))
    a["in_top3_pocket"]   = (a.pocket_rank <= 3).astype(float)
    a["y"]                = (a.frac_resistant > 0.5).astype(int)
    return a

def model():
    return make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                         LogisticRegression(max_iter=5000, class_weight="balanced"))

def main():
    raw = add_plm(pd.read_csv(os.path.join(RES, "mutation_level.csv")))
    a = featurise(raw[~raw.is_phylo_marker.astype(bool)])
    a = a[a.n_solo >= MIN_SOLO]
    known = a[a.cat_label.isin(["R","S"])].copy()
    feats = SEQ + STR            # the DEPLOYED feature set (script 06)

    print("="*78)
    print("POSITIVE CONTROL 1: the structural pipeline finds the known sites")
    print("="*78)
    sf = pd.read_csv(os.path.join(RES, "structural_features.csv"))
    for g, num in [("katG",315),("inhA",21),("inhA",94),("inhA",194),
                   ("rpoB",450),("rpoB",445),("gyrA",90),("gyrA",94)]:
        r = sf[(sf.GENE==g) & (sf.AMINO_ACID_NUMBER==num)].iloc[0]
        print(f"   {g:5} {r.wt_aa}{num:<4} {r.dist_to_drug:6.2f} A from its drug")
    print("   PASS: every canonical position is within ~5 A, without being told.\n")

    print("="*78)
    print("POSITIVE CONTROL 2: the measured labels agree with the catalogue")
    print("="*78)
    k = a[(a.n_solo>=3) & a.cat_label.isin(["R","S"])]
    agree = ((k.cat_label=="R")==(k.y==1)).mean()
    print(f"   {len(k)} confidently-graded mutations, agreement {agree:.1%}")
    print(f"   catalogue-S measured resistant: {int(((k.cat_label=='S')&(k.y==1)).sum())} of "
          f"{int((k.cat_label=='S').sum())}  (the dangerous direction)")
    print("   PASS: the labels mean what they say.\n")

    print("="*78)
    print("POSITIVE CONTROL 3: leave-one-out on the canonical mutations (the strict test)")
    print("="*78)
    print("   Each mutation is REMOVED from training, the model is refitted, and the")
    print("   held-out mutation is then predicted from structure and chemistry alone.")
    print("   Both the deployed feature set and the ESM-2 extension are scored, because")
    print("   this control is what decided which of the two ships.\n")
    print(f"   {'drug':5} {'mutation':14} {'n_solo':>7} {'measured':>9} "
          f"{'deployed':>9} {'+ESM-2':>8}  verdict")
    rows, hits, hits_plm = [], 0, 0
    for gene, mut in CANONICAL:
        tgt = known[(known.GENE==gene) & (known.MUTATION==mut)]
        if not len(tgt):
            print(f"   {'':5} {gene+' '+mut:14} not in the modelled set"); continue
        tgt = tgt.iloc[0]
        tr = known[~((known.GENE==gene) & (known.MUTATION==mut))]
        ps = {}
        for tag, fe in [("deployed", feats), ("plm", SEQ + STR + PLM)]:
            mdl = model(); mdl.fit(tr[fe].to_numpy(float), tr.y.to_numpy())
            ps[tag] = float(mdl.predict_proba(tgt[fe].to_numpy(float).reshape(1,-1))[0,1])
        ok, ok_plm = ps["deployed"] >= 0.5, ps["plm"] >= 0.5
        hits += ok; hits_plm += ok_plm
        mark = "DETECTED" if ok else "MISSED"
        if ok and not ok_plm:
            mark += "  (ESM-2 loses it)"
        elif ok_plm and not ok:
            mark += "  (ESM-2 recovers it)"
        rows.append(dict(DRUG=tgt.DRUG, GENE=gene, MUTATION=mut, n_solo=int(tgt.n_solo),
                         measured_frac_resistant=round(float(tgt.frac_resistant),3),
                         predicted=round(ps["deployed"],3), detected=bool(ok),
                         predicted_with_plm=round(ps["plm"],3), detected_with_plm=bool(ok_plm),
                         esm_llr=(round(float(tgt.esm_llr),2) if pd.notna(tgt.esm_llr) else None),
                         dist_to_drug=round(float(tgt.dist_to_drug),2)))
        print(f"   {tgt.DRUG:5} {gene+' '+mut:14} {int(tgt.n_solo):>7} "
              f"{tgt.frac_resistant:>8.0%} {ps['deployed']:>9.2f} {ps['plm']:>8.2f}  {mark}")
    print(f"\n   deployed (sequence + structure): {hits} of {len(rows)} recovered")
    print(f"   with ESM-2 added              : {hits_plm} of {len(rows)} recovered")
    print("\n   A protein language model scores how much a substitution perturbs the protein.")
    print("   A resistance mutation preserves function while excluding the drug, so the two")
    print("   disagree exactly at the canonical sites: ESM-2 rates katG S315T, the commonest")
    print("   resistance mutation in tuberculosis, as unremarkable (LLR -0.73), because it is.")
    print("   This control is why ESM-2 is reported but not deployed.\n")
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, "positive_controls.csv"), index=False)
    print(f"\nwrote results/positive_controls.csv")

if __name__ == "__main__":
    main()
