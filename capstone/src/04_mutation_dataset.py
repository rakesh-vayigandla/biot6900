#!/usr/bin/env python3
"""Build the mutation-level dataset with solo-mutation attribution.

An isolate carrying several resistance candidates cannot attribute its phenotype to any
one of them. Following the approach the published catalogues use, a mutation earns
phenotype evidence only from isolates where it is the SOLE candidate across that drug's
relevant genes (target plus known compensatory/secondary loci). Without this the labels
are confounded and every downstream number is inflated.
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW  = os.path.join(HERE, "..", "data", "raw")
RES  = os.path.join(HERE, "..", "results")

# drug -> (genes whose structures we model, genes that confound attribution for that drug)
#
# Isoniazid has TWO modelled genes, and that is the point. katG ACTIVATES the prodrug, so
# breaking it anywhere confers resistance and distance should carry little information.
# inhA is what the activated drug then BINDS, so distance should behave there the way it
# does for rifampicin and moxifloxacin. One drug, two genes, opposite predictions from the
# same mechanistic hypothesis. If inhA behaves like katG the hypothesis is wrong.
DRUG_GENES = {
    "INH": (["katG", "inhA"], ["katG", "fabG1", "inhA", "ahpC"]),
    "RIF": (["rpoB"],         ["rpoB", "rpoA", "rpoC"]),
    "MXF": (["gyrA"],         ["gyrA", "gyrB"]),
}
ALL_GENES = sorted({g for _, gs in DRUG_GENES.values() for g in gs})

# Lineage-defining polymorphisms. These are fixed in large parts of the global M.
# tuberculosis population and are not resistance determinants: in this cohort gyrA E21Q is
# present in 99.9% of isolates and carries exactly the background resistance rate (16.3%
# against a 16.3% base), and katG R463L is in 49.9% at 55.9% against a 49.0% base.
# They are excluded from the ATTRIBUTION count only, because counting them makes almost
# every isolate look like it carries multiple candidates (96% of isolates were discarded
# for moxifloxacin before this fix). They are RETAINED in the dataset and flagged, where
# they serve as labelled negative controls.
# The list is taken from prior literature rather than from these phenotypes, so it does
# not leak the labels into the attribution step.
PHYLO_MARKERS = {
    "gyrA": {"E21Q", "S95T", "G247S", "G668D"},
    "katG": {"R463L"},
    "gyrB": {"M291I", "S661T", "P94L", "A403S", "G512R"},
    "rpoB": set(),
}

def is_phylo(gene, mutation):
    return mutation in PHYLO_MARKERS.get(gene, set())

def load_mutations():
    """Stream the 261 MB table, keeping only rows in the genes we care about."""
    path = os.path.join(RAW, "MUTATIONS_GPI.csv.gz")
    keep = ["UNIQUEID", "GENE", "MUTATION", "AMINO_ACID_NUMBER",
            "IS_SNP", "IS_NONSYNONYMOUS", "IS_SYNONYMOUS", "IN_CDS",
            "IS_FILTER_PASS", "IS_HET", "IS_NULL"]
    out, n = [], 0
    for chunk in pd.read_csv(path, chunksize=500_000, low_memory=False, usecols=keep):
        n += len(chunk)
        out.append(chunk[chunk.GENE.isin(ALL_GENES)])
        print(f"    scanned {n:,} rows", end="\r", flush=True)
    df = pd.concat(out, ignore_index=True)
    print(f"    scanned {n:,} rows; kept {len(df):,} in target/confounder genes")
    return df

def main():
    print("loading mutations (streamed)")
    mut = load_mutations()
    pheno = pd.read_csv(os.path.join(RES, "isolate_drug_phenotypes.csv.gz"), low_memory=False)
    struct = pd.read_csv(os.path.join(RES, "structural_features.csv"))

    # candidate = a coding nonsynonymous SNP that passed filters and is unambiguous
    cand = mut[mut.IS_NONSYNONYMOUS & mut.IN_CDS & mut.IS_FILTER_PASS
               & ~mut.IS_HET & ~mut.IS_NULL].copy()
    cand["AMINO_ACID_NUMBER"] = pd.to_numeric(cand["AMINO_ACID_NUMBER"], errors="coerce")
    cand = cand.dropna(subset=["AMINO_ACID_NUMBER"])
    cand["AMINO_ACID_NUMBER"] = cand["AMINO_ACID_NUMBER"].astype(int)
    print(f"candidate nonsynonymous coding mutations: {len(cand):,}")

    rows = []
    for drug, (targets, relevant) in DRUG_GENES.items():
        ph = pheno[pheno.DRUG == drug][["UNIQUEID", "phenotype", "mic", "PREDICTION"]]
        c  = cand[cand.GENE.isin(relevant)]
        c  = c[c.UNIQUEID.isin(ph.UNIQUEID)]
        c["is_phylo"] = [is_phylo(g, m) for g, m in zip(c.GENE, c.MUTATION)]
        c_attrib = c[~c.is_phylo]          # burden counted on non-lineage variants only

        # how many candidates does each isolate carry across the relevant genes?
        burden = c_attrib.groupby("UNIQUEID").size().rename("n_candidates")
        # isolates with zero candidates are informative too (they should be susceptible)
        ph = ph.merge(burden, on="UNIQUEID", how="left")
        ph["n_candidates"] = ph["n_candidates"].fillna(0).astype(int)

        solo_ids = set(ph.loc[ph.n_candidates == 1, "UNIQUEID"])
        c_solo = c[c.UNIQUEID.isin(solo_ids) & c.GENE.isin(targets) & (~c.is_phylo)]
        d = c_solo.merge(ph[["UNIQUEID", "phenotype", "mic", "PREDICTION"]], on="UNIQUEID")
        d["DRUG"] = drug
        rows.append(d)

        # Lineage markers as labelled NEGATIVE CONTROLS.
        # They are kept out of the candidate burden and out of the solo set above, and both
        # exclusions are necessary: an isolate carrying S315T and R463L together cannot
        # credit R463L with anything. But isolates carrying ZERO non-lineage candidates are
        # a clean experiment for exactly these variants, because the marker is then the only
        # thing present. Those isolates give each marker an honest label. A working model
        # must not call them resistant, and katG R463L sits 52 A from the heme, so distance
        # says it should not. They are flagged is_phylo_marker and excluded from training in
        # scripts 05 and 06; they exist to be checked, not to be learned from.
        zero_ids = set(ph.loc[ph.n_candidates == 0, "UNIQUEID"])
        c_ctrl = c[c.UNIQUEID.isin(zero_ids) & c.GENE.isin(targets) & c.is_phylo]
        if len(c_ctrl):
            dc = c_ctrl.merge(ph[["UNIQUEID", "phenotype", "mic", "PREDICTION"]], on="UNIQUEID")
            dc["DRUG"] = drug
            rows.append(dc)

        n_tot = len(ph)
        print(f"\n{drug} ({'+'.join(targets)}): {n_tot:,} isolates with phenotype")
        print(f"   candidate burden: "
              f"{(ph.n_candidates==0).sum():,} none, {(ph.n_candidates==1).sum():,} solo, "
              f"{(ph.n_candidates>1).sum():,} multiple ({100*(ph.n_candidates>1).mean():.1f}% discarded "
              f"as unattributable)")
        print(f"   solo isolates carrying a {'/'.join(targets)} mutation: {len(d):,}")
        if len(c_ctrl):
            print(f"   lineage-marker control isolates (zero candidates): {len(c_ctrl):,}")
        if len(targets) > 1:
            print("   " + "  ".join(f"{g}={int((d.GENE == g).sum()):,}" for g in targets))

    iso = pd.concat(rows, ignore_index=True)

    # aggregate to the mutation level
    agg = (iso.groupby(["DRUG", "GENE", "MUTATION", "AMINO_ACID_NUMBER"])
              .agg(n_solo=("UNIQUEID", "nunique"),
                   n_resistant=("phenotype", lambda s: int((s == "R").sum())),
                   cat_U=("PREDICTION", lambda s: int((s == "U").sum())),
                   cat_R=("PREDICTION", lambda s: int((s == "R").sum())),
                   cat_S=("PREDICTION", lambda s: int((s == "S").sum())))
              .reset_index())
    agg["frac_resistant"] = agg.n_resistant / agg.n_solo

    # The catalogue's consensus call for the MUTATION, condensed from the per-isolate
    # calls of the solo isolates that carry it. The catalogue grades mutations, so these
    # per-isolate calls are near-unanimous; a strict majority is required before we credit
    # the catalogue with a confident call, and anything short of that (including a tie) is
    # "U". This is the split that script 06 trains on: R/S are what the catalogue already
    # knows, U is the set it cannot call and that this project exists to triage.
    n_called = agg.cat_R + agg.cat_S + agg.cat_U
    agg["cat_label"] = np.where(agg.cat_R > n_called / 2, "R",
                        np.where(agg.cat_S > n_called / 2, "S", "U"))

    agg["is_phylo_marker"] = [is_phylo(g, m) for g, m in zip(agg.GENE, agg.MUTATION)]
    agg["ref_aa"] = agg.MUTATION.str[0]
    agg["alt_aa"] = agg.MUTATION.str[-1]
    agg = agg.merge(struct, on=["GENE", "AMINO_ACID_NUMBER"], how="left")

    iso.to_csv(os.path.join(RES, "solo_isolates.csv.gz"), index=False, compression="gzip")
    agg.to_csv(os.path.join(RES, "mutation_level.csv"), index=False)

    print(f"\nmutation-level rows: {len(agg):,}")
    print(agg.groupby("DRUG").agg(
        mutations=("MUTATION", "size"),
        with_structure=("dist_to_drug", lambda s: int(s.notna().sum())),
        n_ge5=("n_solo", lambda s: int((s >= 5).sum()))).to_string())
    print("\nwrote results/mutation_level.csv, results/solo_isolates.csv.gz")

if __name__ == "__main__":
    main()
