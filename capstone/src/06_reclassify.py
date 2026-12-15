#!/usr/bin/env python3
"""The deliverable: classify the mutations the catalogue cannot.

Clinically honest split. The model is trained ONLY on mutations the established
catalogue (CRyPTIC v1.31) already grades confidently, then applied to the ones it returns
"uncertain" for. That is exactly the real situation: you learn from what is catalogued and
must act on what is not. The measured phenotypes of the uncertain mutations are never seen
in training and are used only to score the result.

Baseline to beat: current practice treats an uncertain call as susceptible.
"""
import os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_auc_score, average_precision_score, confusion_matrix
from Bio.Align import substitution_matrices

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
MIN_SOLO = 2

KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,
      'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
VOL= {'A':88.6,'R':173.4,'N':114.1,'D':111.1,'C':108.5,'Q':143.8,'E':138.4,'G':60.1,'H':153.2,
      'I':166.7,'L':166.7,'K':168.6,'M':162.9,'F':189.9,'P':112.7,'S':89.0,'T':116.1,'W':227.8,
      'Y':193.6,'V':140.0}
CHG= {'D':-1,'E':-1,'K':1,'R':1,'H':0.5}
BL = substitution_matrices.load("BLOSUM62")

# Deployment model carries NO frequency feature. At deployment every target mutation is
# rare by construction, so a frequency feature would be asked to extrapolate outside its
# training range exactly where it matters. Frequency stays in the methods comparison
# (script 05), where its job is to prove the structural gain is not a frequency effect.
SEQ = ["position_frac","blosum62","d_hydropathy","d_volume","d_charge",
       "abs_d_hydropathy","abs_d_volume"]
STR = ["dist_to_drug","log_dist","rsa","pocket_rank","pocket_druggability","in_top3_pocket"]
PLM = ["esm_llr","esm_entropy"]          # ESM-2, script 03b

# The DEPLOYED model is sequence + structure. The ESM-2 block is fitted and reported
# beside it, but it is not deployed, and the reason is a control failure rather than a
# held-out score: adding ESM-2 raises AUC on this set from 0.758 to 0.777 while dropping
# positive control 3 (script 08) from 9 of 12 canonical mutations to 7 of 12, losing
# katG S315T, the most common resistance mutation in tuberculosis. A language model scores
# how much a substitution perturbs the protein, but a resistance mutation is one that
# preserves function while excluding the drug, and S315T is tolerated precisely because
# it is a good resistance mechanism. Average ranking improved; recognition of the
# canonical mechanisms got worse. The control exists to catch exactly that, so it is
# honoured. See the report, section 7.
DEPLOY   = "sequence + structure"
WITH_PLM = "sequence + structure + PLM"

def add_plm(a):
    p = os.path.join(RES, "plm_features.csv")
    if os.path.exists(p):
        f = pd.read_csv(p)[["GENE", "MUTATION"] + PLM]
        return a.merge(f, on=["GENE", "MUTATION"], how="left")
    print("  note: results/plm_features.csv not found, PLM features will be empty")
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

def reason(r):
    bits = []
    if pd.notna(r.dist_to_drug):
        bits.append(f"{r.dist_to_drug:.1f} A from {r.ligand}")
    if pd.notna(r.rsa):
        bits.append("buried" if r.rsa < 0.15 else ("partly exposed" if r.rsa < 0.4 else "exposed"))
    if pd.notna(r.pocket_rank):
        bits.append(f"pocket #{int(r.pocket_rank)}")
    if pd.notna(r.blosum62) and r.blosum62 < 0:
        bits.append("non-conservative substitution")
    if pd.notna(getattr(r, "esm_llr", np.nan)) and r.esm_llr < -1:
        bits.append(f"ESM-2 disfavours this substitution (LLR {r.esm_llr:.1f})")
    return "; ".join(bits) if bits else "no structural data"

def main():
    a = featurise(add_plm(pd.read_csv(os.path.join(RES, "mutation_level.csv"))))
    a = a[a.n_solo >= MIN_SOLO]
    # lineage markers are labelled negative controls, not training data (see script 04)
    a = a[~a.is_phylo_marker.astype(bool)]
    train = a[a.cat_label.isin(["R","S"])].copy()
    apply_ = a[a.cat_label == "U"].copy()
    print(f"TRAIN  catalogue-known : {len(train):3d} mutations ({train.y.mean():.0%} resistant)")
    print(f"APPLY  catalogue-U     : {len(apply_):3d} mutations ({train.y.sum()} train positives, "
          f"{apply_.y.sum()} true positives held out)\n")

    results = {}
    for bname, feats in {"sequence only": SEQ, "sequence + structure": SEQ + STR,
                         WITH_PLM: SEQ + STR + PLM}.items():
        mdl = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                            LogisticRegression(max_iter=5000, class_weight="balanced"))
        mdl.fit(train[feats].to_numpy(float), train.y.to_numpy())
        p = mdl.predict_proba(apply_[feats].to_numpy(float))[:, 1]
        auc = roc_auc_score(apply_.y, p); ap = average_precision_score(apply_.y, p)
        results[bname] = (auc, ap, p, mdl, feats)
        print(f"{bname:22} on the uncertain set:  AUC {auc:.3f}   AP {ap:.3f}")

    # clinical framing at a working threshold
    auc, ap, p, mdl, feats = results[DEPLOY]
    apply_["p_resistant"] = p
    print(f"\nBaseline, current practice (call every uncertain mutation susceptible):")
    print(f"   misses all {int(apply_.y.sum())} resistance-causing mutations.\n")
    print(f"{'threshold':>10} {'flagged':>8} {'caught':>7} {'missed':>7} {'false alarms':>13} {'precision':>10}")
    for thr in [0.3, 0.4, 0.5, 0.6, 0.7]:
        pred = (p >= thr).astype(int)
        tn, fp, fn, tp = confusion_matrix(apply_.y, pred, labels=[0,1]).ravel()
        prec = tp/(tp+fp) if tp+fp else np.nan
        print(f"{thr:>10.2f} {tp+fp:>8d} {tp:>7d} {fn:>7d} {fp:>13d} {prec:>10.2f}")

    apply_["p_sequence_only"] = results["sequence only"][2]
    apply_["p_with_plm"]      = results[WITH_PLM][2]
    apply_["structural_reason"] = [reason(r) for _, r in apply_.iterrows()]
    apply_["measured_frac_resistant"] = apply_.frac_resistant
    out = apply_.sort_values("p_resistant", ascending=False)[
        ["DRUG","GENE","MUTATION","n_solo","p_resistant","p_with_plm","p_sequence_only",
         "measured_frac_resistant","dist_to_drug","rsa","pocket_rank","esm_llr",
         "structural_reason"]]
    out.to_csv(os.path.join(RES, "reclassification_table.csv"), index=False)
    print(f"\nwrote results/reclassification_table.csv ({len(out)} uncertain mutations ranked)")
    print("\ntop 10 predicted resistance-causing among catalogue-uncertain mutations:")
    print(out.head(10).to_string(index=False, float_format=lambda v: f"{v:.2f}"))

if __name__ == "__main__":
    main()
