#!/usr/bin/env python3
"""Protein language model features: ESM-2 masked-marginal scores for every mutation.

WHY THIS EXISTS
---------------
Every structural feature in script 03 describes a RESIDUE, not a SUBSTITUTION. Distance
to the drug, relative solvent accessibility and pocket membership are properties of the
position; they are identical for every amino acid you might put there. Positive control 3
(script 08) showed what that costs: all eleven observed substitutions at rpoB position 445
receive byte-identical structural input, yet H445Y is 99% resistant and H445N is 20%.
Structure is silent on which amino acid arrived.

A protein language model is silent on geometry but speaks exactly to that question. ESM-2
is trained to predict masked residues from sequence context alone, so for position p it
returns a full distribution over the 20 amino acids. The log-likelihood ratio

    esm_llr = log P(alt at p) - log P(ref at p)

is a direct statement about how surprising THIS substitution is, given everything the
model learned about this protein family.

The two blocks are NOT independent, and it would be wrong to claim they are: measured on
the 90 modelled mutations, esm_llr correlates with distance to the drug at rho +0.33 and
with relative solvent accessibility at rho +0.46, because buried active-site residues are
also the conserved ones. The precise claim is narrower and is the one that matters here.
WITHIN a single position the structural features have exactly zero variance (0.0000 A of
spread, by construction), while esm_llr spreads by a median of 4.5 and up to 7.1 log
units. At rpoB 445, where eight observed substitutions receive byte-identical structural
input and range from 20% to 100% resistant, that spread is the only signal available.

Scoring follows the masked-marginal protocol of Meier et al., "Language models enable
zero-shot prediction of the effects of mutations on protein function", NeurIPS 2021,
which that paper found to be the best of the four scoring schemes it compared.

DEPENDENCIES AND REPRODUCIBILITY
--------------------------------
This is the one step that needs torch and fair-esm, which are heavy and are NOT in the
project's pinned requirements.txt. That is deliberate and mirrors how Module 5 treats
CADD and REVEL: the scores are PRECOMPUTED once and the result is committed as
results/plm_features.csv, so the rest of the pipeline (scripts 04 to 08) runs end to end
on a clean environment without ever installing a deep learning stack. Re-run this script
only if you want to regenerate the scores:

    pip install torch fair-esm
    python src/03b_plm_features.py

SELF-VALIDATION
---------------
A protein language model is useless if it is reading the wrong protein, and a silent
off-by-one in residue numbering would poison every score without raising an error. So
before scoring anything, this script checks that the reference amino acid recorded in the
mutation table matches the residue actually present at that position in the UniProt
sequence, for every mutation, and refuses to proceed below MIN_AGREEMENT. This is the
same guard used for the PDB numbering offsets in script 03.
"""
import os, sys, json, urllib.request, ssl

import numpy as np
import pandas as pd

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

HERE = os.path.dirname(os.path.abspath(__file__))
RES  = os.path.join(HERE, "..", "results")
DATA = os.path.join(HERE, "..", "data", "sequences")

# Reviewed (Swiss-Prot) entries for Mycobacterium tuberculosis H37Rv. The catalogue and
# CRyPTIC both number against H37Rv, so these are the sequences the mutation calls refer
# to. Every one is verified against the mutation table below before use.
UNIPROT = {
    "katG": "P9WIE5",
    "inhA": "P9WGR1",
    "rpoB": "P9WGY9",
    "gyrA": "P9WG47",
}

# uniprot_position = catalogue_position + OFFSET[gene].
#
# rpoB needs +6, and that is not a coincidence: script 03 applies the same +6 between
# catalogue numbering and PDB 5UH6 chain C. The catalogue numbers M. tuberculosis rpoB
# from the mature protein, six residues short of the UniProt entry, which is why the
# canonical rifampicin mutations are written S450L and H445Y rather than S456L and H451Y.
# Both the structural and the language-model branch therefore agree on one numbering, and
# verify() below proves it rather than assuming it.
OFFSET = {"katG": 0, "inhA": 0, "rpoB": 6, "gyrA": 0}

MODEL_NAME     = os.environ.get("ESM_MODEL", "esm2_t33_650M_UR50D")
MAX_TOKENS     = 1022   # ESM-2 context minus <cls> and <eos>
BATCH          = 4
MIN_AGREEMENT  = 0.95   # refuse to score if the sequence does not match the mutations


# --------------------------------------------------------------------------- sequences
def fetch_sequence(gene, acc):
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, f"{gene}_{acc}.fasta")
    if not os.path.exists(path):
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        print(f"  downloading {gene} ({acc}) from UniProt")
        req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
        with urllib.request.urlopen(req, timeout=120, context=SSL_CTX) as r:
            open(path, "wb").write(r.read())
    lines = open(path).read().splitlines()
    return "".join(l.strip() for l in lines if not l.startswith(">"))


def matches(seq, pos, ref_aa, off):
    """Does the UniProt sequence carry ref_aa at this catalogue position?"""
    p = pos + off
    return 1 <= p <= len(seq) and seq[p - 1] == ref_aa


def verify(gene, seq, muts, off):
    """Every mutation's reference amino acid must match the sequence at that position.

    A silent off-by-one here would poison every score without raising an error, so this
    is a hard gate, not a warning. When it fails it also reports the offset that WOULD
    have worked, because that is almost always what went wrong.
    """
    hit = [matches(seq, int(r.AMINO_ACID_NUMBER), r.ref_aa, off) for _, r in muts.iterrows()]
    ok, bad = sum(hit), len(hit) - sum(hit)
    frac = ok / max(len(hit), 1)
    flag = "OK " if frac >= MIN_AGREEMENT else "BAD"
    print(f"  [{flag}] {gene:5s} len={len(seq):4d}  offset {off:+d}  "
          f"{ok}/{ok+bad} reference residues match ({frac:.1%})")
    for (_, r), h in list(zip(muts.iterrows(), hit)):
        if not h and bad <= 5:
            p = int(r.AMINO_ACID_NUMBER) + off
            got = seq[p - 1] if 1 <= p <= len(seq) else "out-of-range"
            print(f"         unmatched: {r.MUTATION} expects {r.ref_aa}, sequence has {got}")
    if frac < MIN_AGREEMENT:
        scan = sorted(((sum(matches(seq, int(r.AMINO_ACID_NUMBER), r.ref_aa, o)
                            for _, r in muts.iterrows()), o) for o in range(-40, 41)),
                      reverse=True)[:3]
        print(f"         best offsets would be {scan} out of {len(hit)}")
    return frac


# ------------------------------------------------------------------------------ scoring
def window(seq, pos):
    """ESM-2 context is finite. For a protein longer than MAX_TOKENS, score inside a
    window centred on the mutated position. Returns (subsequence, index within it)."""
    if len(seq) <= MAX_TOKENS:
        return seq, pos - 1
    half  = MAX_TOKENS // 2
    start = max(0, min(pos - 1 - half, len(seq) - MAX_TOKENS))
    return seq[start:start + MAX_TOKENS], pos - 1 - start


def main():
    import torch, esm

    muts = pd.read_csv(os.path.join(RES, "mutation_level.csv"))
    muts["ref_aa"] = muts.MUTATION.str[0]
    muts["alt_aa"] = muts.MUTATION.str[-1]
    AA = set("ACDEFGHIKLMNPQRSTVWY")
    muts = muts[muts.ref_aa.isin(AA) & muts.alt_aa.isin(AA)].copy()
    muts = muts[muts.GENE.isin(UNIPROT)].copy()

    print("Sequences and numbering check")
    seqs = {}
    for gene, acc in UNIPROT.items():
        sub = muts[muts.GENE == gene]
        if not len(sub):
            continue
        s = fetch_sequence(gene, acc)
        if verify(gene, s, sub, OFFSET[gene]) < MIN_AGREEMENT:
            sys.exit(f"\nABORT: {gene} sequence does not match the mutation numbering. "
                     f"Check the UniProt accession and OFFSET before trusting any ESM score.")
        seqs[gene] = s

    # Position in the UniProt sequence, and drop the handful that still do not match
    # (katG V1A is a start-codon variant: the protein begins with M, not V). Scoring a
    # mutation whose reference residue is wrong would return a meaningless number, so
    # these are left out and arrive as NaN, which the model's imputer handles.
    muts["upos"] = muts.AMINO_ACID_NUMBER + muts.GENE.map(OFFSET)
    keep = [matches(seqs[r.GENE], int(r.AMINO_ACID_NUMBER), r.ref_aa, OFFSET[r.GENE])
            for _, r in muts.iterrows()]
    dropped = len(muts) - sum(keep)
    muts = muts[keep].copy()
    if dropped:
        print(f"  dropped {dropped} mutation(s) whose reference residue does not match")

    print(f"\nLoading {MODEL_NAME} (first run downloads the weights)")
    model, alphabet = esm.pretrained.__dict__[MODEL_NAME]()
    model.eval()
    bc = alphabet.get_batch_converter()
    torch.set_grad_enabled(False)

    # One masked forward pass per (gene, position). Positions are shared by many
    # substitutions, so score each position once and read off every alternate residue.
    jobs = (muts[["GENE", "upos"]].drop_duplicates()
                 .sort_values(["GENE", "upos"]).values.tolist())
    print(f"Scoring {len(jobs)} unique positions covering {len(muts)} mutations\n")

    logprobs = {}
    for i in range(0, len(jobs), BATCH):
        chunk = jobs[i:i + BATCH]
        items, idxs = [], []
        for gene, pos in chunk:
            sub, j = window(seqs[gene], int(pos))
            items.append((f"{gene}{pos}", sub))
            idxs.append(j)
        _, _, toks = bc(items)
        for k, j in enumerate(idxs):
            toks[k, j + 1] = alphabet.mask_idx          # +1 for the <cls> token
        out = model(toks)["logits"]
        lp  = torch.log_softmax(out, dim=-1)
        for k, (gene, pos) in enumerate(chunk):
            logprobs[(gene, int(pos))] = lp[k, idxs[k] + 1].numpy()
        done = min(i + BATCH, len(jobs))
        print(f"  {done:4d}/{len(jobs)} positions", end="\r", flush=True)
    print(f"  {len(jobs):4d}/{len(jobs)} positions  done      ")

    AAI = [alphabet.get_idx(a) for a in sorted(AA)]
    rows = []
    for _, r in muts.iterrows():
        lp = logprobs[(r.GENE, int(r.upos))]
        ir = alphabet.get_idx(r.ref_aa)
        ia = alphabet.get_idx(r.alt_aa)
        rows.append(dict(GENE=r.GENE, MUTATION=r.MUTATION,
                         AMINO_ACID_NUMBER=int(r.AMINO_ACID_NUMBER),
                         ref_aa=r.ref_aa, alt_aa=r.alt_aa,
                         esm_llr=float(lp[ia] - lp[ir]),
                         esm_logp_ref=float(lp[ir]), esm_logp_alt=float(lp[ia]),
                         esm_entropy=float(-(np.exp(lp[AAI]) * lp[AAI]).sum())))
    out = pd.DataFrame(rows)
    out["esm_model"] = MODEL_NAME
    out.to_csv(os.path.join(RES, "plm_features.csv"), index=False)

    print(f"\nwrote results/plm_features.csv ({len(out)} mutations)")
    print("\nesm_llr by gene (more negative = the model finds the substitution more surprising)")
    print(out.groupby("GENE").esm_llr.describe()[["count", "mean", "min", "max"]].to_string())

    # The headline sanity check: the position structure cannot resolve.
    r445 = out[(out.GENE == "rpoB") & (out.AMINO_ACID_NUMBER == 445)]
    if len(r445):
        print("\nrpoB position 445, where every structural feature is identical:")
        print(r445[["MUTATION", "esm_llr"]].sort_values("esm_llr").to_string(index=False))


if __name__ == "__main__":
    main()
