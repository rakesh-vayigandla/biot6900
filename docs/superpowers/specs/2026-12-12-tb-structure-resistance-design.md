# Capstone design: structure-informed resolution of uncertain TB resistance mutations

Rakesh Vayigandla · BIOT 6900 · drafted 2026-12-12 · due 2026-12-17

## Intent and why

Tuberculosis treatment is increasingly chosen from a sequencing read rather than a culture. A
catalogue maps observed mutations to resistant or susceptible, and the clinician treats
accordingly. The catalogue only grades mutations it has seen often enough; everything else comes
back **U, uncertain**, and the clinician is guessing on a patient with an airborne, lethal,
treatable infection.

This is the same VUS problem as Module 5, with the stakes moved from a risk estimate to a drug
choice. The question: **for the isolate-drug pairs an established catalogue calls uncertain, does
the protein structure contain enough information to predict the measured phenotype?**

Answering it needs truth for mutations the catalogue cannot grade. The CRyPTIC compendium supplies
exactly that: measured minimum inhibitory concentrations for isolates whose mutations the
catalogue declines to classify.

## Goals

1. Quantify the uncertainty burden: how many isolate-drug pairs the CRyPTIC v1.31 catalogue
   returns U for, across the chosen drugs.
2. Build structural features for every nonsynonymous mutation in the target genes, using the
   fpocket and structure workflow from Module 4.
3. Test whether structural features predict resistance **beyond** sequence-level features. This is
   the methods comparison, reported honestly whichever way it lands.
4. Produce a decision-support output: a reclassification table for catalogue-uncertain mutations
   with predicted phenotype, calibrated confidence, and the structural reason.
5. Benchmark against the catalogue where the catalogue is confident, as a correctness check.

## Non-goals

- Re-calling variants from raw reads. CRyPTIC publishes mutation tables; we consume them.
- Molecular dynamics, docking, or free-energy calculation. Out of scope in five days and not
  needed for the question.
- Replacing the WHO catalogue. The output is a ranked hypothesis list for the uncertain subset.
- All 13 drugs. Three drug-target pairs, chosen for data volume and structural tractability.

## Anti-goals (what makes this a failure even if it runs)

- A model that looks good because the same mutation appears in train and test. Grouped splitting
  by mutation is mandatory, not optional. This is the Module 11 leakage lesson.
- Reporting a structural improvement that is really a frequency effect: common mutations are
  easier to predict and also better structurally characterised.
- A pretty structural figure with no predictive claim attached.
- Presenting catalogue agreement as validation of the novel predictions. Those are different
  claims on different mutations.

## Constraints

- Five days, with a report and a 7-minute talk also to produce.
- Everything must run end to end on a clean environment from a README with pinned dependencies.
- No data behind an access agreement. All sources verified open on 2026-12-12.
- Student's existing toolchain: scanpy, sklearn, lifelines, Biopython, fpocket, matplotlib.

## Data (all verified downloadable 2026-12-12)

| Source | What | Size |
|---|---|---|
| `CRyPTIC_reuse_table_20240917.csv` | 12,287 isolates, binary phenotype + MIC + QC for 13 drugs | 5.1 MB |
| `MUTATIONS_GPI.csv.gz` | mutations with `GENE`, `MUTATION`, `AMINO_ACID_NUMBER`, syn/nonsyn, QC flags | 261 MB |
| `PREDICTIONS.csv.gz` | CRyPTIC v1.31 catalogue calls per isolate-drug, values R/S/**U** | 29 MB |
| RCSB PDB | 1SJ2 katG, 5UH6 M.tb transcription complex (rpoB), 5BS8 M.tb gyrase | small |
| AlphaFold DB | fallback models, katG pLDDT 96.1 | small |

Host: `ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/`. No login, no agreement. The
`reuse/` README explicitly invites reuse with citation.

Join key `UNIQUEID` is identical in format across the phenotype, mutation and prediction tables.

## Drug-target pairs

| Drug | Target gene | Structure | Phenotype balance |
|---|---|---|---|
| Isoniazid (INH) | katG | 1SJ2, heme bound | 5,907 R / 6,161 S |
| Rifampicin (RIF) | rpoB | 5UH6, M.tb transcription complex | 4,683 R / 7,414 S |
| Moxifloxacin (MXF) | gyrA | 5BS8, M.tb topoisomerase II | 1,724 R / 10,468 S |

Chosen because each has a different resistance mechanism (prodrug activation, direct drug binding,
target-DNA complex), so a structural signal that holds across all three is not an artifact of one
binding site. 4B6C was rejected: it is *M. smegmatis*, a different organism.

## Approaches considered

**A. Decision-support prototype only.** Predict the uncertain cases, ship a reclassification table.
Most clinical, maps word-for-word onto capstone Option 2. Weakness: no evidence that structure is
what did the work, so the obvious Q&A question has no answer.

**B. Structure-versus-sequence benchmark only.** Clean science, directly extends Module 11's
early-versus-late fusion to feature modalities. Weakness: it is a methods paper with no clinical
deliverable, and a null result leaves nothing to show.

**C. Structural atlas across drugs.** Best figures, least predictive punch. Rejected: the rubric
rewards validation analyses, and an atlas has none.

**Chosen: A with B inside it** (student's decision). The deliverable is the decision-support
output; the methods section is the structure-versus-sequence comparison. The Q&A answer to "does
structure actually help?" is then a number rather than a claim, and a null result still leaves a
working prototype and an honest explanation.

## Method

**Unit of analysis.** Two levels, kept distinct throughout:
- *Mutation level* for the structural feature work and model training.
- *Isolate-drug level* for the clinical framing and the catalogue comparison.

**Solo-mutation attribution.** An isolate carrying several mutations cannot attribute its phenotype
to any one of them. Following the approach the catalogues use, a mutation's phenotype evidence is
counted only from isolates where it is the sole candidate resistance mutation in that drug's
target genes. This is the main methodological subtlety and it is stated in the report.

**Feature blocks.**
- *Sequence*: reference and alternate amino acid, position, BLOSUM62 substitution score, deltas in
  hydrophobicity, charge and volume, gene identity, observed frequency in the cohort.
- *Structure*: distance from the mutated residue to the bound drug or cofactor, relative solvent
  accessibility, fpocket pocket membership and that pocket's druggability score, secondary
  structure, and model confidence where AlphaFold is used.

**Models.** Logistic regression as the interpretable baseline, gradient boosting as the stronger
learner. Trained three ways: sequence only, structure only, both. The comparison is the B part.

**Leakage control.** Cross-validation grouped by mutation, so no mutation appears in both train and
test. Frequency is included as a feature precisely so that a structural gain cannot be a disguised
frequency effect; the report shows performance stratified by how often a mutation is observed.

**Evaluation.**
- Against measured phenotype, on held-out mutations.
- Against the v1.31 catalogue where it is confident (R/S), as a correctness check.
- Headline: accuracy and calibration on the isolate-drug pairs the catalogue calls **U**.

## Deliverables

- `capstone/` in the biot6900 repo: pinned `requirements.txt`, a download script, numbered
  pipeline scripts or notebooks, `README.md` stating the question, how to run it, and what each
  file does.
- 8-10 page report.
- 6-8 slides for a 7-minute talk, plus a prepared Q&A defense.

## Left to the builder

- Exact gradient boosting library and hyperparameters; defaults are acceptable, tuning is not a
  priority.
- Whether relative solvent accessibility comes from DSSP or Biopython's Shrake-Rupley. Shrake-Rupley
  is the fallback if DSSP is not installable in time.
- Whether to add a fourth drug-target pair if time allows. pncA/pyrazinamide (3PL1) is the
  candidate and is explicitly optional.
- Figure styling, following the house style already used in Modules 8, 10, 11 and 12.
