#!/usr/bin/env python3
"""Does structure predict resistance beyond sequence? (the 'B' inside option A)

Unit of analysis is the MUTATION, not the isolate. Isolate-level modelling is degenerate
here: katG S315T alone accounts for 91% of solo isoniazid isolates, so an isolate-level
model mostly measures how often that one variant appears. Classifying a mutation is also
the actual clinical task.

Two validations:
  1. GroupKFold by mutation (no mutation in both train and test).
  2. Leave-one-DRUG-out: train on two drug-target pairs, test on the third. This is the
     strong test. The three targets have different resistance mechanisms (prodrug
     activation, direct drug binding, protein-DNA complex), so transfer across them means
     the model learned structural rules rather than one binding site.

Mutation frequency is included as a sequence feature so a structural gain cannot be a
disguised frequency effect.
"""
import os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_auc_score, average_precision_score
from Bio.Align import substitution_matrices

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
MIN_SOLO = 3     # minimum solo isolates for a mutation to get a trustworthy label

KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,
      'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
VOL = {'A':88.6,'R':173.4,'N':114.1,'D':111.1,'C':108.5,'Q':143.8,'E':138.4,'G':60.1,'H':153.2,
       'I':166.7,'L':166.7,'K':168.6,'M':162.9,'F':189.9,'P':112.7,'S':89.0,'T':116.1,'W':227.8,
       'Y':193.6,'V':140.0}
CHG = {'D':-1,'E':-1,'K':1,'R':1,'H':0.5}
BL  = substitution_matrices.load("BLOSUM62")

SEQ = ["position_frac","blosum62","d_hydropathy","d_volume","d_charge",
       "abs_d_hydropathy","abs_d_volume","log_n_solo"]
STR = ["dist_to_drug","log_dist","rsa","pocket_rank","pocket_druggability","in_top3_pocket"]
# ESM-2 (script 03b). esm_llr scores THIS substitution, esm_entropy scores how constrained
# the position is. The structural block cannot express either: it describes the residue,
# so it is identical for every amino acid you might substitute in.
PLM = ["esm_llr","esm_entropy"]

def add_plm(a):
    """Join the precomputed ESM-2 scores (script 03b). Absent file means the PLM blocks
    are all-NaN, the imputer fills them with the median and those blocks simply carry no
    information: the rest of the pipeline still runs on a clean environment."""
    p = os.path.join(RES, "plm_features.csv")
    if os.path.exists(p):
        f = pd.read_csv(p)[["GENE", "MUTATION"] + PLM]
        return a.merge(f, on=["GENE", "MUTATION"], how="left")
    print("  note: results/plm_features.csv not found, PLM features will be empty")
    for c in PLM:
        a[c] = np.nan
    return a

def build():
    a = pd.read_csv(os.path.join(RES, "mutation_level.csv"))
    a = add_plm(a)
    a = a[a.n_solo >= MIN_SOLO].copy()
    # lineage markers are labelled negative controls, not training data (see script 04)
    a = a[~a.is_phylo_marker.astype(bool)].copy()
    a["ref_aa"] = a.MUTATION.str[0]; a["alt_aa"] = a.MUTATION.str[-1]
    a = a[a.ref_aa.isin(KD) & a.alt_aa.isin(KD)].copy()
    glen = a.groupby("GENE")["AMINO_ACID_NUMBER"].transform("max")
    a["position_frac"]    = a.AMINO_ACID_NUMBER / glen          # comparable across genes
    a["blosum62"]         = [float(BL[x][y]) for x, y in zip(a.ref_aa, a.alt_aa)]
    a["d_hydropathy"]     = a.alt_aa.map(KD) - a.ref_aa.map(KD)
    a["d_volume"]         = a.alt_aa.map(VOL) - a.ref_aa.map(VOL)
    a["d_charge"]         = a.alt_aa.map(CHG).fillna(0) - a.ref_aa.map(CHG).fillna(0)
    a["abs_d_hydropathy"] = a.d_hydropathy.abs(); a["abs_d_volume"] = a.d_volume.abs()
    a["log_n_solo"]       = np.log10(a.n_solo)
    a["log_dist"]         = np.log10(a.dist_to_drug.clip(lower=0.1))
    a["in_top3_pocket"]   = (a.pocket_rank <= 3).astype(float)
    a["y"]                = (a.frac_resistant > 0.5).astype(int)
    return a

def models(seed=0):
    return {
      "logreg": make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                              LogisticRegression(max_iter=5000, class_weight="balanced")),
      "rf":     make_pipeline(SimpleImputer(strategy="median"),
                              RandomForestClassifier(n_estimators=500, min_samples_leaf=2,
                                                     class_weight="balanced", random_state=seed)),
    }

def main():
    a = build()
    print(f"mutations with >= {MIN_SOLO} solo isolates: {len(a)}  "
          f"({a.y.mean():.0%} resistance-associated)")
    print(a.groupby("DRUG").agg(mutations=("MUTATION","size"), resistant=("y","sum"),
                                median_support=("n_solo","median")).to_string())
    blocks = {"sequence only": SEQ, "structure only": STR, "language model only": PLM,
              "sequence + structure": SEQ + STR,
              "sequence + structure + PLM": SEQ + STR + PLM}
    rows = []

    print("\n" + "="*68)
    print("VALIDATION 1: GroupKFold by mutation (pooled across all three drugs)")
    print("="*68)
    print(f"{'feature block':24} {'logreg AUC':>11} {'RF AUC':>8} {'RF AP':>7}")
    base = None
    for bn, fe in blocks.items():
        X = a[fe].to_numpy(float); y = a.y.to_numpy(); g = a.MUTATION.to_numpy()
        r = {}
        for mn, mdl in models().items():
            p = cross_val_predict(mdl, X, y, cv=GroupKFold(n_splits=5), groups=g,
                                  method="predict_proba")[:, 1]
            r[mn] = (roc_auc_score(y, p), average_precision_score(y, p))
        lift = "" if base is None else f"   ({r['logreg'][0]-base:+.3f} vs seq)"
        if bn == "sequence only": base = r["logreg"][0]
        print(f"{bn:24} {r['logreg'][0]:>11.3f} {r['rf'][0]:>8.3f} {r['rf'][1]:>7.3f}{lift}")
        rows.append(dict(validation="grouped_cv", block=bn, logreg_auc=r["logreg"][0],
                         rf_auc=r["rf"][0], rf_ap=r["rf"][1], n=len(a)))

    print("\n" + "="*68)
    print("VALIDATION 2: leave-one-drug-out (train on two targets, test on the third)")
    print("="*68)
    for held in ["INH", "RIF", "MXF"]:
        tr, te = a[a.DRUG != held], a[a.DRUG == held]
        if te.y.nunique() < 2: 
            print(f"  holdout {held}: only one class in test, skipped"); continue
        print(f"\n  holdout {held}  (train {len(tr)} mutations on "
              f"{sorted(tr.DRUG.unique())}, test {len(te)}, {te.y.mean():.0%} resistant)")
        print(f"  {'feature block':24} {'logreg AUC':>11} {'RF AUC':>8}")
        for bn, fe in blocks.items():
            r = {}
            for mn, mdl in models().items():
                mdl.fit(tr[fe].to_numpy(float), tr.y.to_numpy())
                p = mdl.predict_proba(te[fe].to_numpy(float))[:, 1]
                r[mn] = roc_auc_score(te.y.to_numpy(), p)
            print(f"  {bn:24} {r['logreg']:>11.3f} {r['rf']:>8.3f}")
            rows.append(dict(validation=f"holdout_{held}", block=bn,
                             logreg_auc=r["logreg"], rf_auc=r["rf"], rf_ap=np.nan, n=len(te)))

    pd.DataFrame(rows).to_csv(os.path.join(RES, "model_comparison.csv"), index=False)
    a.to_csv(os.path.join(RES, "modelling_table.csv"), index=False)
    print("\nwrote results/model_comparison.csv, results/modelling_table.csv")

if __name__ == "__main__":
    main()
