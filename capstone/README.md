# Structure-informed triage of uncertain TB drug-resistance mutations

BIOT 6900 capstone · Rakesh Vayigandla · Northeastern University

---

## The question

Tuberculosis treatment is increasingly chosen from a sequencing read rather than from a
culture. A catalogue maps each observed mutation to **R** (resistant) or **S**
(susceptible), and the clinician prescribes accordingly. But a catalogue can only grade
mutations it has seen often enough. Everything else comes back **U, uncertain**, and in
practice an uncertain call is treated as susceptible, so the patient is given a drug
that may not work.

**For the isolate-drug pairs an established catalogue calls uncertain, does the protein
structure contain enough information to predict the measured phenotype?**

This is the variant-of-uncertain-significance problem, with the stakes moved from a risk
estimate to a drug choice. It is answerable because the CRyPTIC compendium publishes
laboratory-measured MICs for 12,287 isolates, including isolates whose mutations the
catalogue declines to classify. Those measured phenotypes are the ground truth that the
catalogue does not have.

## What this produces

A ranked **reclassification table** for the mutations the catalogue cannot call, each
with a predicted phenotype, a probability, and the structural reason behind it:

| drug | gene | mutation | n | p(resistant) | measured | structural reason |
|---|---|---|---|---|---|---|
| INH | katG | W91R | 2 | 0.99 | 1.00 | 6.8 A from HEM; buried; pocket #2; non-conservative substitution |
| MXF | gyrA | D94H | 30 | 0.92 | 0.73 | 5.1 A from MFX; partly exposed; non-conservative substitution |

Full table: [`results/reclassification_table.csv`](results/reclassification_table.csv).

## Headline results

| | |
|---|---|
| Isolate-drug pairs the catalogue cannot call | **1,553 of 29,314** (5.3%) |
| Of those, actually resistant by measured MIC | **23.0%** |
| Catalogue-uncertain mutations triaged | 80 (16 genuinely resistance-causing) |
| Sequence features alone, AUC | 0.682 |
| **Sequence + structure, AUC** | **0.758** |
| Resistance-causing mutations caught at p >= 0.5 | **12 of 16** (14 at p >= 0.30) |
| Current practice (uncertain treated as susceptible) catches | **0 of 16** |

The structural gain also holds on the full modelled set under cross-validation grouped by
mutation: random forest AUC rises from **0.694** (sequence) to **0.821** (sequence +
structure) across 90 mutations.

**An ESM-2 protein language model block was added, measured, and deliberately not
deployed.** It raises every aggregate score (pooled CV 0.821 to 0.834, uncertain-set AUC
0.758 to 0.777) while dropping positive control 3 from **9 of 12** canonical mutations to
**7 of 12**, losing *katG* S315T, the commonest resistance mutation in tuberculosis. A
language model scores how far a substitution perturbs the protein; a resistance mutation
preserves function while excluding the drug. The control exists to catch that trade, so it
decides it. Both models are reported, in Section 6.7 of the report.

**The central finding is mechanistic, and isoniazid is the control.** Distance from the
mutated residue to the bound drug predicts resistance wherever the drug **binds** the
protein, and fails for the enzyme that **activates** the prodrug. Counting mutations whose
measured majority phenotype is resistant:

| gene | drug | relationship | Spearman rho | within 5 A | beyond 10 A |
|---|---|---|---|---|---|
| *rpoB* | rifampicin | drug binds it | **-0.75** (p = 3e-08) | 14/22 | **0/14** |
| *gyrA* | moxifloxacin | drug binds it (with DNA) | **-0.51** (p = 0.003) | 3/4 | **1/21** |
| *inhA* | isoniazid | **activated** drug binds it | **-0.66** (p = 0.051) | **5/5** | **1/4** |
| *katG* | isoniazid | **activates** the prodrug | -0.32 (p = 0.017) | 5/7 | **20/36** |

***katG* is the only gene in which distant mutations cause resistance.** It does not bind
isoniazid; it switches the prodrug on, so breaking the enzyme anywhere confers resistance
and there is no binding site for a distance to be measured from.

The decisive part is that **isoniazid appears on both sides of the line**. *katG* activates
the drug and *inhA* binds its activated form, so the comparison is within a single drug, on
the same isolates, through the same code. Pooled, the three binding targets give rho =
**-0.704** (p = 3.2e-13) with **1 of 33** mutations beyond 15 A resistant, against **11 of
24** for *katG*.

Stated honestly, *inhA* on its own is suggestive rather than conclusive: 9 mutations,
p = 0.051, and InhA is a small protein whose residues barely reach 15 A. What is conclusive
is the contrast, which was predicted in advance and came out in the predicted direction.

The rule this yields can be applied **before** running the method: use structure-based
triage on proteins the drug binds, not on prodrug activators. Note the unit is the **gene**,
not the drug.

## How to run it

Requires Python 3.11 and roughly 300 MB of downloads and 2 GB of free disk.

```bash
cd capstone
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python src/01_download_data.py      # CRyPTIC tables + PDB structures (~300 MB, one time)
python src/02_build_cohort.py       # phenotypes joined to catalogue calls
python src/03_structural_features.py
# src/03b_plm_features.py is OPTIONAL: it needs torch + fair-esm and its output is
# committed as results/plm_features.csv, so the pipeline below runs without them.
python src/04_mutation_dataset.py   # streams the 261 MB mutation table, ~3 min
python src/05_model.py              # structure vs sequence benchmark
python src/06_reclassify.py         # the deliverable
python src/07_figures.py
```

Scripts are numbered and must run in order; each writes to `results/` and reads only what
the previous ones wrote. Re-running any script is safe and overwrites its own outputs.
The downloader is idempotent and skips files already present.

**One external, non-pip dependency: [fpocket](https://github.com/Discngine/fpocket)**
(binding-pocket detection, used in script 03).

```bash
brew install fpocket                        # macOS
conda install -c conda-forge fpocket        # Linux
```

The pipeline degrades gracefully without it: the two pocket features are dropped, the run
is labelled accordingly, and every other result still reproduces. If fpocket is installed
but returns zero pockets, check that no directory in the repository path contains a
non-ASCII character; fpocket is a C program and cannot create its scratch directory under
one. Script 03 works around this by running in a temporary directory.

## What each file does

### `src/`

| file | what it does |
|---|---|
| `01_download_data.py` | Fetches the four CRyPTIC tables from the EBI FTP mirror and four structures from RCSB. Idempotent; logs to `data/download.log`. |
| `02_build_cohort.py` | Reshapes phenotypes to long form, joins them to the v1.31 catalogue's per-isolate calls, filters to HIGH/MEDIUM quality and binary R/S, and quantifies how often the catalogue returns U. |
| `03_structural_features.py` | Per-residue structural features for the four targets (*katG* 1SJ2, *inhA* 1ZID, *rpoB* 5UH6, *gyrA* 5BS8): distance to the bound drug or cofactor, Shrake-Rupley solvent accessibility (computed in the full biological assembly, not the isolated chain), relative SASA against Tien et al. 2013 maxima, and fpocket pocket rank and druggability. Resolves the PDB-to-gene numbering offsets, which must be derived against the numbering Biopython reports (mmCIF `auth_seq_id`). |
| `04_mutation_dataset.py` | Streams the 261 MB mutation table in chunks, applies **solo-mutation attribution**, excludes lineage markers from attribution while retaining them as labelled negative controls, and aggregates to one row per mutation with its measured resistance fraction and the catalogue's consensus call. |
| `03b_plm_features.py` | **Optional, precomputed.** ESM-2 (650M) masked-marginal log-likelihood ratios per mutation, scored against the UniProt H37Rv sequences. Gates on a hard numbering check: *katG*, *inhA* and *gyrA* match at 100% with no offset, *rpoB* only after a **+6 offset**, independently reproducing the offset script 03 derives from PDB 5UH6. Needs `torch` and `fair-esm`, which are NOT in `requirements.txt`; the output is committed, so nothing downstream requires them. |
| `05_model.py` | The structure-versus-sequence benchmark. Five feature blocks, two models, two validation schemes: GroupKFold by mutation, and leave-one-drug-out. |
| `06_reclassify.py` | **The deliverable.** Trains only on catalogue-known mutations, applies to catalogue-uncertain ones, scores against their held-out measured phenotypes, and writes the ranked table with structural reasons. |
| `08_positive_controls.py` | **Controls, positive and negative.** Reproduces the structural and label checks under their proper names, and runs the strict test: each of twelve textbook resistance mutations is removed from training entirely, the model refitted, and that mutation predicted from structure and chemistry alone. Writes `results/positive_controls.csv`. |
| `07_figures.py` | The four report figures. Palette checked for colourblind separation and print contrast. |

### `results/`

| file | contents |
|---|---|
| `catalogue_uncertainty.csv` | Per drug: pairs, catalogue R/S/U counts, and the measured resistance rate among U. |
| `isolate_drug_phenotypes.csv.gz` | The quality-filtered cohort, one row per isolate-drug pair. |
| `structural_features.csv` | One row per residue per modelled gene. |
| `mutation_level.csv` | One row per mutation: solo support, measured resistance fraction, catalogue call, structural features. |
| `solo_isolates.csv.gz` | The isolates each mutation's label was earned from. |
| `model_comparison.csv` | Every AUC in the benchmark. |
| `modelling_table.csv` | The featurised matrix script 05 trained on. |
| `reclassification_table.csv` | The deliverable. |
| `positive_controls.csv` | Leave-one-out predictions for the twelve canonical resistance mutations, for both the deployed model and the ESM-2 extension. |
| `plm_features.csv` | Precomputed ESM-2 scores per mutation. Committed so `03b` need not be re-run. |

### `figures/`

Filenames follow the order the figures were built; the numbering in the report follows
reading order, so the two differ.

| file | report | shows |
|---|---|---|
| `fig2_catalogue_uncertainty.png` | Figure 1 | How often the catalogue is uncertain, and how dangerous that uncertainty is. |
| `fig3_model_comparison.png` | Figure 2 | AUC by feature block under both validation schemes. |
| `fig1_distance_vs_resistance.png` | Figure 3 | The mechanism finding, faceted by target. |
| `fig4_uncertain_roc.png` | Figure 4 | ROC on the held-out uncertain set, sequence versus sequence + structure. |

### Report

[`Capstone_Report.md`](Capstone_Report.md) and [`Capstone_Report.pdf`](Capstone_Report.pdf),
10 pages. Rebuild with `./build_pdf.sh` (needs pandoc and Google Chrome).

## Method notes that matter

**Solo-mutation attribution.** An isolate carrying several candidate mutations cannot
attribute its phenotype to any one of them. Following the approach published catalogues
use, a mutation earns phenotype evidence only from isolates where it is the sole
candidate across that drug's relevant genes. Without this, labels are confounded and
every downstream number is inflated.

**Lineage markers are excluded from attribution, not from the data.** Several variants
(gyrA E21Q, S95T, G247S, G668D; katG R463L) are fixed in large parts of the global
*M. tuberculosis* population and are not resistance determinants. Counting them as
candidates made 96% of moxifloxacin isolates look multi-mutant and unattributable. The
list comes from prior literature, not from these phenotypes, so it does not leak labels.

They are **retained as labelled negative controls**, which takes a specific piece of care.
A marker cannot be credited from a solo isolate, since an isolate carrying both katG S315T
and R463L cannot attribute anything to R463L. But isolates carrying **zero** non-lineage
candidates are a clean experiment for exactly these variants. Labelled that way, all five
sit far below their cohort base rates: gyrA E21Q is 2.7% resistant across 5,451 control
isolates against a 16.3% base rate, and katG R463L is 11.2% across 2,513 against 49.0%.
They are flagged `is_phylo_marker`, excluded from model training, and excluded from the
Figure 1 correlations, where five known-susceptible long-distance variants would otherwise
inflate every one of them.

**Controls run in both directions.** Negative controls are the five lineage markers above,
which must not be flagged and are not. Positive controls are three: the structural pipeline
places every canonical resistance position within about 5 A of its drug without being told;
the measured labels agree with the catalogue 87.5% of the time where the catalogue is
confident, with zero catalogue-S mutations measuring resistant; and in the strict test,
**9 of 12 textbook resistance mutations are recovered after being removed from training
entirely**. The three failures are all in *rpoB*, and they expose a real limitation: the
structural features describe a **residue**, not a **substitution**, so all eight observed
changes at *rpoB* 445 get identical structural input while their measured phenotypes
differ. See limitation 7.

**Leakage control.** Cross-validation is grouped by mutation, so no mutation appears in
both train and test. Mutation frequency is included as a sequence feature precisely so
that a structural gain cannot be a disguised frequency effect.

**The deployment model carries no frequency feature.** At deployment every target mutation
is rare by construction, so a frequency feature would be asked to extrapolate outside its
training range exactly where it matters. Frequency stays in the methods comparison, where
its job is to prove the structural gain is real.

**Isoniazid is modelled through two genes on purpose.** *katG* activates the prodrug and
*inhA* is what the activated drug binds, so a single drug supplies both an activator and a
binding target and the mechanistic hypothesis makes opposite predictions for them. This is
the control that removes the "isoniazid is just different" objection.

**Modelling is at the mutation level, not the isolate level.** Isolate-level modelling is
degenerate here: katG S315T alone accounts for 91% of solo isoniazid isolates, so an
isolate-level model mostly measures how often that one variant appears. Classifying a
mutation is also the actual clinical task.

## Limitations

These are real and are stated up front rather than buried.

1. **Precision is low.** At a 0.5 threshold the model flags 36 mutations to catch 12, so
   most flags are false alarms. The output is therefore framed as **triage for
   phenotypic testing**, not as a replacement for the catalogue.
2. **Coverage is 49.6%.** Only 771 of the 1,553 uncertain isolate-drug pairs involve a
   mutation in a modelled gene. Adding *inhA* moved this by less than one point, because
   the dominant *inhA* resistance route is a **promoter** mutation that changes how much
   protein is made rather than its shape. There is no residue to measure, so no structural
   method can reach it. Roughly half the clinical problem is untouched, and part of that
   half is untouchable by this class of method.
3. **Rifampicin's uncertain set is nearly all susceptible** (3.6% resistant among covered
   pairs), so the prototype cannot be meaningfully evaluated on that drug.
4. **Support is thin for many mutations.** The reclassification set requires only two solo
   isolates per mutation, so individual measured fractions are noisy.
5. **One structure per target.** No conformational ensemble, no molecular dynamics, no
   free-energy calculation. These were explicit non-goals given the time available.
6. **Structure cannot resolve different substitutions at the same position.** Every change
   at *rpoB* 445 receives identical distance, accessibility and pocket input, yet H445D is
   97% resistant and H445N is 20%. 18% of modelled mutations sit at such mixed positions.
   Found by positive control 3. **This limitation survived an attempt to remove it:** the
   ESM-2 block is substitution-level by construction and still failed to recover the three
   *rpoB* controls, because it scores perturbation where resistance needs preserved
   function. The fix is a mechanism-aware one, estimating the change in drug binding for
   the specific substituted residue, not a general sequence model.
7. **One prodrug activator.** *inhA* strengthened the binding-target side of the
   comparison, not the activator side, so the mechanistic rule still rests on a single
   example of the case it predicts will fail. Ethionamide and *ethA* would be the test.

## Data sources and citation

All data is openly available with no access agreement, verified 2026-12-12.

- **CRyPTIC compendium**, release June 2022, from
  `ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/`. The `reuse/` README explicitly
  invites reuse with citation. Catalogue calls are CRyPTIC v1.31.
  *The CRyPTIC Consortium. A data compendium associating the genomes of 12,289
  Mycobacterium tuberculosis isolates with quantitative resistance phenotypes to 13
  antituberculosis drugs. PLoS Biology, 2022.*
- **RCSB PDB**: 1SJ2 (*M. tuberculosis* catalase-peroxidase KatG, heme bound), 1ZID (InhA
  with the isonicotinic-acyl-NADH adduct, that is, activated isoniazid, bound), 5UH6
  (*M. tuberculosis* RNA polymerase transcription initiation complex with rifampicin),
  5BS8 (*M. tuberculosis* DNA gyrase cleavage complex with moxifloxacin), 3PL1 (PncA,
  downloaded for an optional fifth target that was not pursued).
- Relative solvent accessibility maxima: *Tien et al., Maximum allowed solvent
  accessibilities of residues in proteins. PLoS ONE, 2013.*

Design document: [`docs/superpowers/specs/2026-12-12-tb-structure-resistance-design.md`](../docs/superpowers/specs/2026-12-12-tb-structure-resistance-design.md)
