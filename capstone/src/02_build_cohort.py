#!/usr/bin/env python3
"""Join measured phenotypes to catalogue predictions and quantify the uncertainty burden.

Produces the number that motivates the project: how often an established catalogue
(CRyPTIC v1.31) declines to call an isolate, and what the measured phenotype was in
exactly those cases.
"""
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW  = os.path.join(HERE, "..", "data", "raw")
RES  = os.path.join(HERE, "..", "results")
os.makedirs(RES, exist_ok=True)

DRUGS = {"INH": "isoniazid", "RIF": "rifampicin", "MXF": "moxifloxacin"}
GOOD_QUALITY = {"HIGH", "MEDIUM"}   # CRyPTIC phenotype quality grades

def main():
    reuse = pd.read_csv(os.path.join(RAW, "CRyPTIC_reuse_table_20240917.csv"), low_memory=False)
    preds = pd.read_csv(os.path.join(RAW, "PREDICTIONS.csv.gz"), low_memory=False)
    preds = preds[preds["DEFAULT_CATALOGUE"] == True]
    print(f"isolates in reuse table : {len(reuse):,}")
    print(f"catalogue rows          : {len(preds):,}  "
          f"({preds['CATALOGUE_NAME'].iloc[0]} {preds['CATALOGUE_VERSION'].iloc[0]})")
    print(f"phenotype quality grades: "
          f"{sorted(reuse['INH_PHENOTYPE_QUALITY'].dropna().unique().tolist())}\n")

    # phenotypes: wide -> long
    long = []
    for code in DRUGS:
        cols = {f"{code}_BINARY_PHENOTYPE": "phenotype",
                f"{code}_MIC": "mic",
                f"{code}_PHENOTYPE_QUALITY": "quality"}
        d = reuse[["UNIQUEID"] + list(cols)].rename(columns=cols)
        d["DRUG"] = code
        long.append(d)
    pheno = pd.concat(long, ignore_index=True)

    df = pheno.merge(preds[["UNIQUEID", "DRUG", "PREDICTION"]], on=["UNIQUEID", "DRUG"], how="inner")
    print(f"joined isolate-drug pairs: {len(df):,}")

    df = df[df["quality"].isin(GOOD_QUALITY) & df["phenotype"].isin(["R", "S"])].copy()
    print(f"after quality + R/S filter: {len(df):,}\n")

    rows = []
    print(f"{'drug':14} {'pairs':>7} {'cat R':>7} {'cat S':>7} {'cat U':>7} {'U %':>7} "
          f"{'R among U':>10} {'U-burden':>9}")
    for code, name in DRUGS.items():
        d = df[df.DRUG == code]
        n = len(d)
        vc = d["PREDICTION"].value_counts()
        nU = int(vc.get("U", 0))
        u = d[d.PREDICTION == "U"]
        r_among_u = (u["phenotype"] == "R").mean() if len(u) else float("nan")
        rows.append(dict(drug=code, name=name, pairs=n,
                         cat_R=int(vc.get("R", 0)), cat_S=int(vc.get("S", 0)), cat_U=nU,
                         pct_U=100*nU/n, resistant_among_U=r_among_u))
        print(f"{name:14} {n:>7,} {int(vc.get('R',0)):>7,} {int(vc.get('S',0)):>7,} "
              f"{nU:>7,} {100*nU/n:>6.1f}% {r_among_u:>9.1%} {nU:>9,}")

    summ = pd.DataFrame(rows)
    summ.to_csv(os.path.join(RES, "catalogue_uncertainty.csv"), index=False)
    df.to_csv(os.path.join(RES, "isolate_drug_phenotypes.csv.gz"), index=False, compression="gzip")

    tot_u = summ["cat_U"].sum()
    print(f"\nTOTAL isolate-drug pairs the catalogue cannot call: {tot_u:,} "
          f"({100*tot_u/len(df):.1f}% of {len(df):,})")
    print(f"of those, {summ['resistant_among_U'].mul(summ['cat_U']).sum()/max(tot_u,1):.1%} "
          f"are actually resistant by measured phenotype.")
    print("\nwrote results/catalogue_uncertainty.csv, results/isolate_drug_phenotypes.csv.gz")

if __name__ == "__main__":
    main()
