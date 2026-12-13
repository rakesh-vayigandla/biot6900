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
| MXF | gyrA | D94H | 30 | 0.88 | 0.73 | 5.1 A from MFX; partly exposed; non-conservative substitution |

Full table: [`results/reclassification_table.csv`](results/reclassification_table.csv).

## Headline results

| | |
|---|---|
| Isolate-drug pairs the catalogue cannot call | **1,553 of 29,314** (5.3%) |
| Of those, actually resistant by measured MIC | **23.0%** |
| Catalogue-uncertain mutations triaged | 79 (16 genuinely resistance-causing) |
| Sequence features alone, AUC | 0.698 |
| **Sequence + structure, AUC** | **0.772** |
| Resistance-causing mutations caught at p >= 0.5 | **13 of 16** |
| Current practice (uncertain treated as susceptible) catches | **0 of 16** |

The structural gain also holds on the full modelled set under cross-validation grouped by
mutation: random forest AUC rises from **0.740** (sequence) to **0.855** (sequence +
structure) across 83 mutations.

**The central finding is mechanistic.** Distance from the mutated residue to the bound
drug predicts resistance for targets the drug binds directly, and not for an enzyme that
activates a prodrug:

| drug / target | mechanism | Spearman rho | mutations > 15 A from drug |
|---|---|---|---|
| rifampicin / rpoB | drug binds the protein directly | **-0.75** (p = 3e-08) | 0% resistant (n = 11) |
| moxifloxacin / gyrA | drug binds the protein-DNA complex | **-0.51** (p = 0.003) | 7% resistant (n = 21) |
| isoniazid / katG | enzyme **activates** the prodrug | -0.32 (p = 0.017) | **53% resistant** (n = 24) |

katG does not bind isoniazid; it switches the prodrug on. Breaking the enzyme anywhere
causes resistance, so there is no binding site for a distance to be measured from. This
explains the weak isoniazid transfer in leave-one-drug-out validation as mechanism rather
than noise, and it yields a rule that can be applied before running the method: use
structure-based triage on direct drug-binding targets.

## How to run it

Requires Python 3.11 and roughly 300 MB of downloads and 2 GB of free disk.

```bash
cd capstone
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python src/01_download_data.py      # CRyPTIC tables + PDB structures (~300 MB, one time)
python src/02_build_cohort.py       # phenotypes joined to catalogue calls
python src/03_structural_features.py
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
| `03_structural_features.py` | Per-residue structural features from the PDB entries: distance to the bound drug or cofactor, Shrake-Rupley solvent accessibility (computed in the full biological assembly, not the isolated chain), relative SASA against Tien et al. 2013 maxima, and fpocket pocket rank and druggability. Resolves the PDB-to-gene numbering offsets. |
| `04_mutation_dataset.py` | Streams the 261 MB mutation table in chunks, applies **solo-mutation attribution**, excludes lineage markers from attribution, and aggregates to one row per mutation with its measured resistance fraction and the catalogue's consensus call. |
| `05_model.py` | The structure-versus-sequence benchmark. Three feature blocks, two models, two validation schemes: GroupKFold by mutation, and leave-one-drug-out. |
| `06_reclassify.py` | **The deliverable.** Trains only on catalogue-known mutations, applies to catalogue-uncertain ones, scores against their held-out measured phenotypes, and writes the ranked table with structural reasons. |
| `07_figures.py` | The four report figures. Okabe-Ito palette, validated colourblind-safe. |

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
9 pages. Rebuild with `./build_pdf.sh` (needs pandoc and Google Chrome).

## Method notes that matter

**Solo-mutation attribution.** An isolate carrying several candidate mutations cannot
attribute its phenotype to any one of them. Following the approach published catalogues
use, a mutation earns phenotype evidence only from isolates where it is the sole
candidate across that drug's relevant genes. Without this, labels are confounded and
every downstream number is inflated.

**Lineage markers are excluded from attribution, not from the data.** Several variants
(gyrA E21Q, S95T, G247S, G668D; katG R463L) are fixed in large parts of the global
*M. tuberculosis* population and are not resistance determinants. gyrA E21Q is present in
99.9% of these isolates and carries exactly the background resistance rate. Counting them
as candidates made 96% of moxifloxacin isolates look multi-mutant and unattributable.
They are excluded from the candidate count only, and retained in the dataset flagged,
where they act as labelled negative controls. The list comes from prior literature, not
from these phenotypes, so it does not leak labels into the attribution step.

**Leakage control.** Cross-validation is grouped by mutation, so no mutation appears in
both train and test. Mutation frequency is included as a sequence feature precisely so
that a structural gain cannot be a disguised frequency effect.

**The deployment model carries no frequency feature.** At deployment every target mutation
is rare by construction, so a frequency feature would be asked to extrapolate outside its
training range exactly where it matters. Frequency stays in the methods comparison, where
its job is to prove the structural gain is real.

**Modelling is at the mutation level, not the isolate level.** Isolate-level modelling is
degenerate here: katG S315T alone accounts for 91% of solo isoniazid isolates, so an
isolate-level model mostly measures how often that one variant appears. Classifying a
mutation is also the actual clinical task.

## Limitations

These are real and are stated up front rather than buried.

1. **Precision is low.** At a 0.5 threshold the model flags 38 mutations to catch 13, so
   most flags are false alarms. The output is therefore framed as **triage for
   phenotypic testing**, not as a replacement for the catalogue.
2. **Coverage is 48.7%.** Only 757 of the 1,553 uncertain isolate-drug pairs involve a
   mutation in a gene whose structure is modelled here. The rest sit in *inhA*, *ahpC*,
   *rpoC* and elsewhere, so roughly half the clinical problem is untouched.
3. **Rifampicin's uncertain set is nearly all susceptible** (3.6% resistant among covered
   pairs), so the prototype cannot be meaningfully evaluated on that drug.
4. **Support is thin for many mutations.** The reclassification set requires only two solo
   isolates per mutation, so individual measured fractions are noisy.
5. **One structure per target.** No conformational ensemble, no molecular dynamics, no
   free-energy calculation. These were explicit non-goals given the time available.

## Data sources and citation

All data is openly available with no access agreement, verified 2026-12-12.

- **CRyPTIC compendium**, release June 2022, from
  `ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/`. The `reuse/` README explicitly
  invites reuse with citation. Catalogue calls are CRyPTIC v1.31.
  *The CRyPTIC Consortium. A data compendium associating the genomes of 12,289
  Mycobacterium tuberculosis isolates with quantitative resistance phenotypes to 13
  antituberculosis drugs. PLoS Biology, 2022.*
- **RCSB PDB**: 1SJ2 (*M. tuberculosis* catalase-peroxidase KatG, heme bound), 5UH6
  (*M. tuberculosis* RNA polymerase transcription initiation complex with rifampicin),
  5BS8 (*M. tuberculosis* DNA gyrase cleavage complex with moxifloxacin), 3PL1 (PncA,
  downloaded for an optional fourth target that was not pursued).
- Relative solvent accessibility maxima: *Tien et al., Maximum allowed solvent
  accessibilities of residues in proteins. PLoS ONE, 2013.*

Design document: [`docs/superpowers/specs/2026-12-12-tb-structure-resistance-design.md`](../docs/superpowers/specs/2026-12-12-tb-structure-resistance-design.md)
