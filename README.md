# BIOT 6900 coursework
Rakesh Vayigandla

Environment: Python 3.11 (biot6900 conda env).

Each module has its own folder. Notebooks use paths relative to their own folder, so open and run them from there.

```
module1/   setup notebook
module2/   multi-omics target identification (T2D)
module3/   target triage with protein language models (T2D)
module4/   structure-based druggability (T2D)
module5/   variant interpretation (CYP2C19)
module6/   polygenic risk score portability (Alzheimer's PGS000334)
module7/   knowledge graph in Neo4j (T2D)
module8/   single-cell and spatial omics: HER2/ERBB2 in breast cancer
module9/   clinical NLP: signal vs leakage (DKA)
module10/  medical imaging AI: build it, then break it (PathMNIST)
portfolio1/ Portfolio Deliverable 1: T2D multi-omics target discovery package (Labs 2-4)
portfolio2/ Portfolio Deliverable 2: T2D genomics and precision medicine case study (Labs 5-8)
```

## Module 1
`module1/module1_setup.ipynb`. All of Parts A to C ran cleanly. Part D left commented out.

## Module 2: Multi-omics target identification
- `module2/BIOT6900_Module2_Starter.ipynb`: main notebook (Parts 1 to 3). Runs top to bottom with Restart & Run All.
- `module2/BIOT6900_Module2_Part2_LoadRealCPTAC copy.ipynb`: turns the LinkedOmics CPTAC breast cancer downloads into the Part 1 input files.
- `module2/Module2_Report.md`: written report for Part 3.
- `module2/targets_t2d.csv`: ranked target list (hand-off to Week 3).
- `module2/prepare_t2d_data.py`: downloads and builds the Part 3 tables.

Data, one folder per part, in `module2/data/`:
- `part1_cptac_brca/`: processed CPTAC breast cancer matrices used by Part 1.
- `part2_cptac_brca_raw/`: raw LinkedOmics downloads used in Part 2.
- `part3_t2d/`: type 2 diabetes tables used by Part 3 (islet RNA from GEO GSE76894, UK Biobank plasma proteomics from Gadd et al. 2024, Open Targets GWAS evidence). The raw downloads (~100 MB) are not committed; run `python prepare_t2d_data.py` from `module2/` to rebuild them (needs `pip install openpyxl`).

Notes / what didn't work:
- For Part 3 I used type 2 diabetes instead of Alzheimer's (disease choice was open). I first tried rheumatoid arthritis, but the only proteomics table I found had 168 proteins, which left too few genes after the join.
- The T2D join is limited to 1,024 genes by the plasma protein panel (~1,460 proteins), so some well-known T2D genes (PPARG, TCF7L2, SLC30A8, KCNJ11) drop out. This is discussed in the report.

## Module 3: Target triage with protein language models
Disease: type 2 diabetes (continuing from Module 2).
- `module3/BIOT6900_Module3_Assignment.ipynb`: assignment notebook (Steps 1 to 7). Runs top to bottom with Restart & Run All.
- `module3/BIOT6900_Module3_Part2_RealData.ipynb`: lab Part 2 notebook.
- `module3/Module3_Report.pdf`: written report (`Module3_Report.md` is the editable source).
- `module3/targets_t2d_w3.csv`: re-ranked targets with small-molecule and antibody tractability priors (hand-off to Week 4).
- `module3/figures/module3_modality_map.png`: modality map used in the report.
- `module3/data/`: the Module 3 data pack (ESM C embeddings, training panel, anchor variant scores).

Notes:
- Input is my Module 2 file, read from `../module2/targets_t2d.csv`. It already uses `gene` and `score` columns, so no renaming was needed. The only change to the provided settings is that `TARGETS_FILE` path.
- All 15 top targets mapped to the proteome, so there were no unmapped genes. CRH was in the training panel and was removed before fitting (leakage guard).
- I added one extra cell after Step 4 that validates the small-molecule and antibody priors separately with the family split.

## Module 4: Structure-based druggability
Disease: type 2 diabetes. Targets: **LPL** (P06858, Module 2 rank 1) and **CTSZ** (Q9UBR2, Module 2 rank 15), the two targets the Module 3 report sent forward to Week 4.
- `module4/BIOT6900_Module4_Assignment.ipynb`: assignment notebook (Steps 1 to 7). Runs top to bottom with Restart & Run All.
- `module4/BIOT6900_Module4_Part1_ToyModel.ipynb`, `BIOT6900_Module4_Part2_RealData_1.ipynb`, `BIOT6900_Module4_Demo_DrugPocket.ipynb`: lab notebooks (Step 8 p53 numbers come from Part 2).
- `module4/Module4_Report.pdf`: written report (`Module4_Report.md` is the editable source).
- `module4/structure_assessment_t2d.csv`: summary table with the druggability calls.
- `module4/figures/`: plots from the notebook used in the report.

Notes:
- Experimental structures: LPL 6OB0 chain A (LPL-GPIHBP1 complex with a bound small molecule); CTSZ 1DEU chain A (procathepsin X, no small-molecule ligand, so the ligand-site check applies to LPL only).
- `module4/structures/` (AlphaFold models, PDB files, fpocket output) is not committed; the notebook downloads everything again.
- fpocket was installed into the biot6900 env with `conda install -c conda-forge fpocket`. If the notebook says fpocket is not found, make sure the kernel is the biot6900 env (its `bin/` must be on PATH).

## Module 5: Variant interpretation
Gene: **CYP2C19**. I was not assigned a gene on the allocation list, so I chose CYP2C19 myself.
- `module5/BIOT6900_Module5_Part3_Assignment.ipynb`: assignment notebook (Q1 to Q6). Runs top to bottom with Restart & Run All.
- `module5/Module5_Report.pdf`: written report (`Module5_Report.md` is the editable source).
- `module5/pgx_classified_CYP2C19.csv`: the 33 VUS with their CADD band, evidence and provisional call.

Notes / what didn't work:
- **AlphaGenome Atlas: not run.** I did not have an API key, so `SKIP_ATLAS = True`; the Atlas part of the report is answered from reasoning.
- **Calibration:** CYP2C19 has no P/LP variants in ClinVar, so CADD cannot be calibrated on it alone. I pooled it with DPYD (fetched and cached the same way); 130 of the 135 labeled variants in the pooled calibration come from DPYD, which the report discusses.
- `module5/data/` (MyVariant.info cache) is not committed; the notebook re-downloads it.
- The template's text cells had cell type `md`, which Jupyter rejects as invalid, so I changed them to `markdown` to make the notebook run. No text was changed.

## Module 6: PRS portability across ancestries
Score: PGS Catalog **PGS000334** (22-SNP Alzheimer's score, provided with the course data), applied to 2,336 people from 1000 Genomes phase 3.
- `module6/BIOT6900_Module6_Part3_Graded_Starter.ipynb`: graded notebook. `USE_DEMO = False`; Section 2 shows `source: REAL` with the file checksums. Runs top to bottom with Restart & Run All.
- `module6/Module6_Report.pdf`: written report, including the proof-of-data block (`Module6_Report.md` is the editable source).
- `module6/figures/`: PRS distribution by ancestry and calibration by ancestry.
- `module6/BIOT6900_Module6_Toy_PRS.ipynb`, `BIOT6900_Module6_Part2_RealPRS.ipynb`: lab Parts 1 and 2.

Notes:
- The phenotype in this cohort is simulated (1000 Genomes has no disease labels), so AUC and calibration are illustrative.
- My earlier modules used type 2 diabetes, but the genotype file contains only the 22 Alzheimer's score SNPs and the phenotype was simulated from that score, so I used the provided Alzheimer's score rather than a T2D one.
- `module6/data/` (the Canvas data pack) is not committed.
- **Extra, not graded (`module6/t2d_extra/`):** my Part I disease is T2D, so I also ran the distribution analysis on two real PGS Catalog T2D scores (PGS003733 EUR-derived, PGS003735 AFR-derived), extracting the 287 genotypes they need straight from the 1000 Genomes VCFs for the same 2,336 people. There is no T2D phenotype for 1000 Genomes, so it reports the PRS distribution only, with no AUC. See the appendix of the report, `t2d_extra/build_t2d_prs.py` and `t2d_extra/t2d_prs_by_ancestry.csv`. The raw VCF extract (`t2d_extra/raw/`) is not committed.

## Portfolio Deliverable 1: Multi-omics target discovery package
Disease: type 2 diabetes (the same disease as Modules 2-4). A 6-page synthesis of Labs 2-4, ending in a ranked target shortlist (LPL, CSF1, IL17RB, CTSZ).
- `portfolio1/Portfolio1_T2D_Target_Package.pdf`: the package (`.md` is the editable source).
- `portfolio1/figures/`: Venn diagram of layer coverage, multi-omics integration plot, and AlphaFold structure figure with pockets. These were re-plotted from the committed Lab 2 tables and Lab 4 AlphaFold/fpocket outputs; no new analysis.
- Underlying work: `module2/` (ranked table `targets_t2d.csv`), `module3/`, `module4/`.

## Module 7: Knowledge graph (Neo4j)
Disease: type 2 diabetes. A **77-node, 84-relationship** graph in Neo4j AuraDB Free: 25 genes, 19 GWAS lead variants, 17 Reactome pathways, 9 approved drugs, 5 phenotypes, and 2 diseases (T2D plus non-alcoholic fatty liver disease as the related disease that shares phenotypes).
- `module7/BIOT6900_Module7_Starter.ipynb`: assignment notebook (Parts A to E). Runs top to bottom with Restart & Run All.
- `module7/Module7_Report.pdf`: written report (`Module7_Report.md` is the editable source).
- `module7/my_knowledge_graph.png`: the graph colored by node kind, with a legend.
- `module7/nodes.csv`, `module7/edges.csv`: the node and edge tables.
- `module7/biomarker_ranking.csv`: PageRank fused with the Module 2/3 gene evidence.
- `module7/data/targets_t2d.csv`: the gene evidence table built from my Module 2/3 results plus Open Targets.

Notes / what didn't work:
- **Credentials are not committed.** The notebook reads them from `module7/neo4j_credentials.txt` (the Aura "Download credentials" file), which is git-ignored.
- The AuraDB Free instance had paused itself after a few days, so the first connection attempt failed to resolve the host; resuming it in the Aura console fixed it.
- Data sources: Open Targets (GWAS credible sets, HPO phenotypes, Reactome pathways, ChEMBL drug mechanisms), queried October 2026. Every edge carries a `source` and `confidence` property.
- I added one extra cell after the provided visualization cell that redraws the same graph with a node-kind legend and degree-scaled nodes, and one after the PageRank cell that fuses PageRank with the gene evidence into a single ranked table.

## Module 8: Single-cell and spatial omics

**Name:** Rakesh Vayigandla.
**Chosen target gene:** **ERBB2 (HER2)**.
**Anything that did not run:** the provided starter crashed three times before it would execute: the HVG cell, `sc.pp.neighbors`, and scVI training, all in cells marked *(provided)*. All three are fixed and the notebook now runs clean with Restart & Run All; the causes and fixes are listed below. The scVI step ran on **CPU (60 epochs), not the Explorer GPU (200 epochs)**, so scVI is undertrained; this is why Harmony was chosen and it is discussed in the report.

Part 1 is 10 donors / 20,000 cells from the CZ CELLxGENE Census (version 2025-11-08); Part 2 is the 10x Visium section `V1_Breast_Cancer_Block_A_Section_1`.
- `module8/BIOT6900_Module8_Assignment_Starter.ipynb`: assignment notebook (Parts 1 and 2, all TODOs). Runs top to bottom with Restart & Run All.
- `module8/Module8_Report.pdf`: written report for Part 3 (`Module8_Report.md` is the editable source).
- `module8/figures/`: figures exported from the notebook run.
- `module8/BIOT6900_Module8_SingleCell_Toy_pbmc3k.ipynb`, `BIOT6900_Module8_Spatial_Toy_Visium.ipynb`: lab notebooks.

Headline result: ERBB2 is ~10.7x higher in malignant cells than in genuine T cells (0.64 vs 0.06 mean, 36.8% vs 2.5% expressing), and spatially it is highest in the epithelial-rich domains (1.65, 1.64, 1.53) and lowest in the stromal/immune pair (0.98, 1.22). Neighborhood enrichment shows an immune-excluded tumor: 35 of 36 domain pairs avoid each other, and the only above-chance interface is domains 0-1 (z = +7.9).

**A bug in the provided `broad_type()` helper.** It tests `"t cell" in ct` as a substring, and the Census label `"malignant cell"` ends in `"t cell"`, so every malignant cell is silently relabeled `T` (`"mast cell"` and `"myofibroblast cell"` too). **8,526 of the 10,880 cells labeled `T` - 78% - are actually `malignant cell`.** Uncorrected, the notebook reports ERBB2 as a T-cell gene, which is the opposite of the real biology. I left `broad_type()` exactly as provided and added one clearly marked extra cell that measures the error and re-derives the labels.

Integration: **Harmony was used, not scVI.** Harmony wins on both axes at once - donor mixing -0.076 vs -0.032, biology preserved 0.043 vs 0.035, combined 0.119 vs 0.068 - and converged in under a second against 60 epochs of CPU training. Caveat in the report: scVI falls back to 60 CPU epochs instead of 200 GPU epochs, so it is probably undertrained.

Notes / what didn't work - **the provided starter does not run on a current package stack.** Three separate failures, all in cells the notebook marks *(provided)*:
1. **`sc.pp.highly_variable_genes` crashed** with `ValueError: reciprocal condition number 1.159e-14`. Two donors (`pal_Patient 0056`, `pal_Patient 0178`) were sequenced on the shallower 10x 3' v2 chemistry and have only ~720 distinct mean values across ~14,600 genes, so the per-donor `seurat_v3` loess fit is singular. Fixed by passing **`span=0.5`** (scanpy's default is 0.3); `flavor`, `n_top_genes`, `layer` and `batch_key` are unchanged. Tested: 0.3 fails, 0.4-0.8 all work. **This is the only edit to any provided cell.**
2. **`sc.pp.neighbors` crashed** with `AttributeError: 'csr_array' object has no attribute 'getnnz'`. pynndescent 0.7.0 returns a scipy sparse *array*, while scanpy 1.11.5 (already the latest) calls `.getnnz()`, which exists only on `csr_matrix`. Fixed in the environment with `pip install --no-deps "pynndescent==0.5.13"`, so no code changed. pynndescent is used only by scanpy and umap-learn, so no other module is affected.
3. **`vae.train()` segfaulted** (SIGSEGV) on the first batch. This is OpenMP thread contention, not memory - peak RSS was 0.72 GB. Fixed by running the notebook with **`OMP_NUM_THREADS=1`**, an environment variable only, so the scVI cell is byte-identical to the template. Tested: 1 thread works, 2/4/8 all segfault.

To reproduce: `OMP_NUM_THREADS=1 jupyter nbconvert --to notebook --execute --inplace BIOT6900_Module8_Assignment_Starter.ipynb` from `module8/`.

Other changes, all disclosed: `TARGET` was set to `ERBB2` from the template's `EPCAM` (the template line says to choose); the 2.3 TODO cell also scores canonical tumor/stroma/immune marker panels per domain, since that TODO asks to relate the domains to those regions; and the extra labelling cell described above. The 22 markdown cells are the provided ones with the six interpretation answers filled in. `module8/data/` (Census cache and the Visium download) is not committed.

## Portfolio Deliverable 2: Genomics and precision medicine case study

Disease: type 2 diabetes, the same thread as Modules 2-4, 7 and Portfolio 1. An 8-page synthesis of Labs 5-8 built around the Part I targets (LPL, CSF1, IL17RB, CTSZ), ending in a precision-medicine recommendation and a validation plan for the top novel finding, TNFRSF11A.

- `portfolio2/Portfolio2_T2D_Precision_Medicine_Case_Study.pdf`: the case study (`.md` is the editable source).
- `portfolio2/figures/`: the six report figures, numbered in document order.
- `portfolio2/report.css`: the stylesheet used to build the PDF.

**No new analysis.** Every number comes from an already-committed lab output. Figures 1 and 2 were re-plotted for this report from `module7/biomarker_ranking.csv` and `module5/pgx_classified_CYP2C19.csv`; Figures 3 to 6 are the Lab 6, 7 and 8 figures as generated.

To rebuild the PDF: `pandoc Portfolio2_T2D_Precision_Medicine_Case_Study.md -f gfm+implicit_figures -t html5 --standalone -V document-css=false -o tmp.html`, inject `report.css` before `</head>`, then print with headless Chrome. The `-V document-css=false` flag matters: pandoc's default template sets `@media print { body { font-size: 12pt } }`, which silently overrides the stylesheet and makes the page count unresponsive to typography.

Notes on scope, all stated in the case study itself:
- **Lab 5 analysed CYP2C19, not a Part I target**, because I was not on the gene allocation list. Section 2 frames it as pharmacogenomics for a T2D patient via clopidogrel response, which is a claim about co-medication rather than about diabetes genetics.
- **Lab 8 analysed breast cancer**, because the CELLxGENE Census query and the Visium section were fixed by the assignment. Section 5 presents it as a method whose conclusion transfers while its tissue does not, and states that it provides no cell-type evidence about any T2D target.
- **Lab 6's graded phenotype is simulated**, so its AUC and calibration numbers are illustrative. The ancestry conclusion is carried by the real T2D scores in `module6/t2d_extra/` (PGS003733 and PGS003735), which report distribution only because 1000 Genomes has no T2D phenotype.

## Module 9: Clinical NLP, signal vs leakage
Disease: **diabetic ketoacidosis (DKA)**, an acute complication of the type 2 diabetes thread from Modules 2-7. All patients and notes are synthetic, generated inside the notebook from my configuration (`SEED = 2020300`, my student ID).
- `module9/BIOT6900_Module9_Notebook3_Graded.ipynb`: the graded notebook, with the D1-D4 answers written in its markdown cells. Runs top to bottom with Restart & Run All.

Configuration and findings:
- **Signals (causes, documented at admission):** severe acidosis, altered mental status, precipitating infection.
- **Consequences (interventions on deteriorating patients, my planted leakage):** pressors, intubation, comfort care.
- **The two injected wildcards:** `lactate_not_clearing` is genuine early signal (admission note only, 1.2x enriched in those who died); `renal_replacement` is leakage (final note only, 5.7x enriched, and the single most important feature in the model).
- **AUROC:** 0.929 with everything, 0.858 with my declared leakage removed, **0.739 with all leakage removed**. The one wildcard I had not declared cost more (-0.119) than all three declared leaks combined (-0.071).
- Assertion check: naive keyword counting found 206 patients with severe acidosis; assertion-aware extraction found 132, so negation handling removed 74 false positives.

Notes:
- I added one cell before Part D (clearly labeled) that reports which note each concept appears in and how enriched it is by outcome. That timing evidence is what the D2 answer argues from, rather than relying on the importance plot alone.
- Nothing failed to run.

## Module 10: Medical imaging AI - build it, then break it

**Name:** Rakesh Vayigandla.
**My confounder:** a **stain / scanner colour cast** - a global per-channel gain plus gamma shift applied to every tumour tile, standing in for slides processed at a different laboratory or on a different scanner.
**Anything that did not run:** nothing failed. One deviation from the provided setup: **no `pathmnist_tumour_vs_normal_subset.npz` was posted on Canvas**, so the notebook uses the starter's own documented fallback and downloads PathMNIST at `DL_SIZE=64`, rebuilding the same 600/400/600 subset locally. Tiles are therefore 64 px upscaled to 128 px where the provided Notebook 2 used native 128 px, which is why accuracies land near but not exactly on its figures.

- `module10/BIOT6900_Module10_Assignment.ipynb`: the graded notebook (Parts A-E). Runs top to bottom with Restart & Run All, ~10 min on a laptop CPU, no GPU.
- `module10/Module10_Report.pdf`: the 4-page report (`Module10_Report.md` is the editable source).
- `module10/figures/`: figures exported from the notebook run.
- `module10/BIOT6900_Module10_Toy_MedNIST.ipynb`: the Part I toy lab notebook.

There was **no starter notebook on Canvas** for this lab, so per the assignment ("start from Notebook 2 as your pipeline template, or the provided starter notebook") this notebook was written from scratch using the provided `BIOT6900_Module10_Real_Pathology_executed.ipynb` as the template. Reused from it: the ImageNet preprocessing, `TileDataset`, the training loop, the Grad-CAM setup including the `minmax_keep_high` fix, and the hand-built occlusion map. New here: the colour-cast confounder, the severity calibration against the control, the dose-response experiment, and all interpretation.

Headline result - **a model with perfect validation accuracy that is a coin flip on honest data:**

| | clean model | confounded model (s=1.0) |
|---|---|---|
| validation accuracy | 0.968 | **1.000** |
| accuracy on clean test data | **0.950** | **0.583** |
| tumour recall with cast / without | 0.953 / 0.943 | 1.000 / **0.167** |
| normal tiles flipped to "tumour" by the cast | **5.0%** (the control) | **81.7%** |

The clean control is what makes this proof rather than suspicion: shown the identical cast images it flips only 5.0%, which rules out "any unfamiliar input confuses any network" - the objection that invalidated the dark-edge-band attempt in Notebook 2. A dose-response check at s=2.0 strengthens every reliance measure (recall without cast falls to 0.023, flip rate rises to 97.0%) while the control stays flat at 4.7%.

**The finding worth the most:** Grad-CAM and occlusion **did not catch this confounder.** Because the cast is global rather than a local mark, there is no location for a spatial map to point at. The maps do change (Grad-CAM correlation before vs after the cast is only +0.089, occlusion -0.014) but they move from tissue to other tissue and never indicate the cause. A reviewer applying the checklist's "is the heat on plausible morphology?" would pass a model scoring 0.583. What caught it were the two checks that require perturbing the input and re-measuring: stain robustness and the clean control.

`module10/data/` (MedNIST, the PathMNIST download and the rebuilt subset) is not committed; the notebook rebuilds it.


## Module 11: Multimodal fusion - where you combine matters

**Name:** Rakesh Vayigandla.
**My target:** **5-year survival** (alive vs deceased), chosen over subtype and stage because it is the only option with genuine multimodal signal here, and because it keeps the Part D subgroup analysis by PAM50 non-circular.
**Anything that did not run:** nothing failed. One deviation from the assignment text: **no `data/brca_multimodal.npz` was posted on Canvas**, so `load_cohort()` falls through to its synthetic stand-in and the notebook prints `DATA SOURCE: SYNTHETIC STAND-IN (not real data)`. This is the same source the provided Notebook 2 demonstration ran on, whose output carries the identical banner. The report states this in its first section and Section 7 separates the conclusions that survive the substitution from the one number that does not.

- `module11/module11_assignment.ipynb`: the graded notebook (Parts A-D). Runs top to bottom with Restart & Run All, under a minute on a laptop CPU, execution counts 1-12 with no errors.
- `module11/Module11_Report.pdf`: the 4-page report (`Module11_Report.md` is the editable source).
- `module11/figures/scoreboard.png`: the fusion scoreboard, exported from the notebook run.

Cohort: expression and clinical cover 950 patients, imaging covers 616, so the matched cohort is **616 and 334 (35.2%) drop out**. The dropout does not select on outcome (label rate 48.0% full, 47.9% matched, 48.2% dropped). All transforms are fitted on the 431 training rows only: expression 800 dims to 50 PCs, imaging 128 to 24, clinical standardized and left at 6.

Headline result - **fusion per se bought almost nothing; where you fuse bought everything:**

| strategy | test AUC | vs best single |
|---|---|---|
| genomics only | 0.712 | |
| imaging only | 0.599 | |
| clinical only | 0.559 | |
| late fusion | 0.716 | **+0.004** |
| **early fusion** | **0.831** | **+0.119** |
| joint fusion | 0.815 | +0.103 |

Late fusion averages one probability per modality, so it can only combine evidence each modality already expresses alone. This cohort's risk includes a **cross-modal interaction** (`1.25 * g_x * i_x`), a product of a gene signature and an image signature that is near-worthless in either modality by itself. Late fusion recovers the main effects and is structurally blind to the product; early and joint see the raw blocks together and can learn it.

**The finding worth the most:** the subgroup ranking does not survive its own error bars. Early fusion scores 0.805 on Basal (n=43) and 0.891 on LumB (n=39), but a 2,000-sample bootstrap puts those at [0.662, 0.921] and [0.773, 0.978], which **overlap**, so the ranking is not statistically resolved. Her2 (n=25, 12 events) has an interval 0.3 of AUC wide and is flagged as indicative only. The conclusion is not "this model is worse for Basal patients" but "185 test patients cannot certify subgroup performance either way".

On missing slides, early fusion degrades worse (0.831 to 0.762 with a mean-imputed imaging block) than late fusion (0.716 to 0.691, dropping the vote), yet **early-with-imputation still beats late in both scenarios**, so early fusion is the deployment choice. What it gives up is legibility: it returns a confident number from a vector that is 30% fabricated, with nothing marking that patient as different. The report argues for a mandatory modality-availability flag, and for a dedicated genomics-plus-clinical model rather than imputation if slides are missing often.

## Module 12: Clinical trial design - a biomarker-enriched CVOT in T2D

**Name:** Rakesh Vayigandla.
**My disease:** **type 2 diabetes**, the thread carried since Part I. The signature is the five-gene target set from Part I and Portfolio Deliverable 2 (CSF1, TNFRSF11A, CTSZ, IL17RB, LPL), with **LPL weighted negative** because my Part I proteomics showed higher plasma LPL is protective.
**Anything that did not run:** nothing failed. The ClinicalTrials.gov v2 API was live, so Part E used real registry data and no cached fallback was needed. One substitution to note: **T2D has no public per-patient survival cohort carrying expression for these five genes**, and the notebook's `load_cohort()` defaults to the GBSG2 breast-cancer dataset. Rather than analyse the wrong disease I generated a labelled T2D stand-in cohort at `module12/data/cohort.csv` from a stated hazard model. The trial design document discloses this in Section 1 and separates what it supports from what it cannot in Section 7.

- `module12/BIOT6900_Module12_Graded_ClinicalTrials.ipynb`: the graded notebook (Parts A-F plus a proportional-hazards check). Restart & Run All clean, execution counts 1-9, no errors, about a minute plus the API call.
- `module12/Module12_TrialDesign.pdf`: the 4-page trial design document (`Module12_TrialDesign.md` is the source).
- `module12/data/cohort.csv`: the labelled T2D cohort (900 patients, 165 events, 48-month follow-up, 1:1 randomised).
- `module12/figures/`, `module12/threshold_sensitivity.csv`, `module12/ctgov_cache.csv`: outputs from the run.

**Endpoint:** time to first 3-point MACE, not a glycaemic surrogate, because the signature is built on inflammatory and lipid biology and because ACCORD showed moving HbA1c does not reliably move outcomes.

Signature is **prognostic**: 48-month event rates 13.3% / 18.7% / 23.0% across tertiles, three-group log-rank p = 0.0071, HR 1.367 per SD (95% CI 1.174 to 1.592).

Signature is also **predictive**, which is what justifies enrichment rather than stratification:

| tertile | n | events | treatment HR | 95% CI | p |
|---|---|---|---|---|---|
| low | 300 | 40 | **1.697** | 0.906 to 3.176 | 0.099 |
| intermediate | 300 | 56 | 0.804 | 0.476 to 1.358 | 0.414 |
| high | 300 | 69 | **0.483** | 0.292 to 0.796 | 0.0043 |

Interaction HR 0.574, p = 0.00042. The effect **reverses sign** across tertiles, so an all-comers trial would randomise low-signature patients to a therapy they do not benefit from and may be harmed by.

**The finding worth the most:** enrichment does not pay indefinitely. Tightening the threshold cuts the number randomised monotonically (4,506 at all-comers down to 132 at the top 15%), but the number **screened** bottoms out around the top 40% at ~619 and then *rises* to 878 at the top 15%, because the eligible fraction shrinks faster than the required sample. Since a biomarker trial pays for screening, not randomisation, the efficient cut is nearer the top 40% than the tightest one available.

**Power and feasibility:** HR 0.70 (deliberately conservative against the observed 0.483, which is a subgroup estimate and biased upward), event rate 0.23, dropout 0.15 gives **247 events and 1,262 patients**. Accrual at 0.8/site/month needs **80 sites to finish inside 24 months** at the 95th percentile; 40 sites takes 39.5 months. The registry shows 71 T2D trials actively competing for patients, a median active phase 2/3 enrollment of 320, and **25% of trials with a stated stop reason cite accrual**. Verdict: feasible, but a genuine phase 3 programme.

Proportional hazards tested rather than assumed: scaled Schoenfeld p = 0.939 (signature), 0.654 (treatment), 0.775 (prior CVD), 0.084 (age). No evidence against it.
