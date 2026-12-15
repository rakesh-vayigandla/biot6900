# Structure-Informed Triage of Uncertain Tuberculosis Resistance Mutations

## When a drug-resistance catalogue says "I don't know", the protein structure often does, and the drug's mechanism says when it will not

Rakesh Vayigandla · BIOT 6900, AI-Powered Biotech Workflows · Capstone · December 2026

---

## 1. The problem, and why it is a problem for patients

Tuberculosis kills more people than any other single infectious agent, and almost all of
those deaths are preventable, because the disease is curable with drugs that have existed
for decades. What makes it lethal is giving the wrong ones. A patient started on a drug
their infection is already resistant to stays infectious, transmits, and accumulates
further resistance while the clock runs.

The old way to choose correctly was to grow the organism in each drug and see what
happened. *Mycobacterium tuberculosis* doubles roughly once a day, so that answer takes
weeks, and treatment cannot wait. The field has therefore moved toward choosing therapy
from a sequencing read. The World Health Organization now endorses sequencing-based
resistance prediction, and the mechanism is a **catalogue**: a lookup table mapping each
observed mutation to R for resistant or S for susceptible. Sequence the isolate, look up
its mutations, prescribe accordingly, in days rather than weeks.

The catalogue has a hole in it, and the hole is structural rather than incidental. A
catalogue can only grade a mutation it has observed often enough to be confident about.
Resistance mutations are drawn from a long tail: a handful are extremely common, and
hundreds are each seen a few times worldwide. For everything in that tail the catalogue
returns a third value, **U, uncertain**, meaning it declines to call.

What happens next is the part that matters. In practice an uncertain call is treated as
susceptible, because you have to prescribe something and the catalogue has given you no
reason not to use the first-line drug. That default is a decision disguised as an absence
of one, and it is wrong whenever the uncertain mutation is in fact a resistance mutation.

This is the variant-of-uncertain-significance problem from clinical genetics, with two
differences. More urgent, because the consequence is not an adjusted risk estimate but a
drug that does not work in a patient with an airborne, lethal, treatable infection. More
tractable, because here the ground truth exists: the CRyPTIC consortium has published
measured minimum inhibitory concentrations for 12,287 isolates, including thousands whose
mutations the catalogue cannot grade. Those measurements are the answer key.

So the question this project asks is:

> **For the isolate-drug pairs an established catalogue calls uncertain, does the protein
> structure contain enough information to predict the measured phenotype?**

The intuition is simple. A catalogue is a frequency argument: this mutation has been seen
often enough alongside resistance to believe the association. Structure is a mechanistic
argument: this residue sits against the drug, and replacing it with something bigger and
differently charged should disrupt binding. The mechanistic argument does not need the
mutation to be common, which is exactly the property the long tail requires.

## 2. What this project delivers

Two things, deliberately coupled.

**A decision-support prototype.** A ranked reclassification table for the mutations the
catalogue cannot call, each carrying a predicted phenotype, a probability, and the
structural reason behind it, so a laboratory can see *why* a mutation was flagged rather
than being asked to trust a number.

**The methods evidence underneath it.** A head-to-head comparison of sequence against
structural features under two validation schemes, so "does structure actually do the work
here?" is answered with a measurement rather than a claim. The honest answer turned out to
be more interesting than a uniform yes.

Everything runs end to end from pinned dependencies; the README gives the commands.

## 3. Data

All sources are openly available with no access agreement, verified on 2026-12-12.

| Source | What it supplies | Size |
|---|---|---|
| `CRyPTIC_reuse_table_20240917.csv` | 12,287 isolates, binary phenotype, MIC and quality grade for 13 drugs | 5.1 MB |
| `MUTATIONS_GPI.csv.gz` | Per-isolate mutations with gene, amino acid change, position, synonymy and QC flags | 261 MB |
| `PREDICTIONS.csv.gz` | CRyPTIC v1.31 catalogue calls per isolate-drug pair, values R / S / **U** | 29 MB |
| RCSB PDB | 1SJ2 (KatG, heme bound), 1ZID (InhA, isonicotinic-acyl-NADH adduct bound), 5UH6 (RNA polymerase complex, rifampicin bound), 5BS8 (DNA gyrase complex, moxifloxacin bound) | small |

The `PREDICTIONS` table is what makes the project possible without reproducing an external
catalogue: it carries CRyPTIC's own per-isolate R/S/U calls, so the uncertain set is
defined by the catalogue itself rather than by my reconstruction of it. The join key
`UNIQUEID` is identical in format across all three tables.

### Drug-target pairs

Three drugs and **four** targets, chosen on mechanism rather than convenience.

| Drug | Target gene | Structure | Relationship to the drug |
|---|---|---|---|
| Rifampicin (RIF) | *rpoB* | 5UH6, rifampicin bound | Drug **binds** the protein directly |
| Moxifloxacin (MXF) | *gyrA* | 5BS8, moxifloxacin bound | Drug binds the **protein-DNA complex** |
| Isoniazid (INH) | *inhA* | 1ZID, INH-NAD adduct bound | **Activated** drug binds this protein |
| Isoniazid (INH) | *katG* | 1SJ2, heme bound | Enzyme **activates** the prodrug |

**Isoniazid appears twice, and that is the control.** Isoniazid is a prodrug. KatG does not
bind it as a target; KatG is the enzyme that oxidises it into the active INH-NAD adduct,
and that adduct then binds and inhibits InhA. So within a single drug there is one
activator and one binding target, and the mechanistic hypothesis makes **opposite
predictions for them**: distance should predict resistance in *inhA* and should not in
*katG*.

Each structure has its drug or cofactor physically present in the crystal, which is what
makes "distance to the drug" a measurable quantity rather than a docking estimate. For
*katG* there is no bound isoniazid, so the reference point is the heme, where the
activation chemistry happens.

## 4. Methods

### 4.1 Cohort construction

Phenotypes were reshaped to one row per isolate-drug pair and joined to the catalogue's
call for that same pair. Pairs were kept only where CRyPTIC graded the phenotype HIGH or
MEDIUM quality and the measured phenotype was binary R or S. This yields **29,314
isolate-drug pairs** across the three drugs.

### 4.2 Solo-mutation attribution

This is the main methodological subtlety in the project, and getting it wrong invalidates
everything downstream.

An isolate that carries four candidate resistance mutations and tests resistant tells you
almost nothing about any one of them. If you naively credit all four, every mutation that
happens to co-occur with a true resistance mutation inherits its phenotype, and the labels
become a measure of linkage rather than of causation.

Following the approach published catalogues use, a mutation earns phenotype evidence only
from isolates where it is the **sole** candidate across that drug's relevant genes. For
isoniazid the relevant set is *katG*, *fabG1*, *inhA* and *ahpC*; for rifampicin *rpoB*,
*rpoA* and *rpoC*; for moxifloxacin *gyrA* and *gyrB*. Of these, *katG*, *inhA*, *rpoB* and
*gyrA* are the four whose structures are modelled. Candidates are nonsynonymous coding
SNPs that passed CRyPTIC's filters and are neither heterozygous nor null.

The cost is real. Rifampicin loses 34.2% of its isolates as unattributable, because *rpoC*
compensatory mutations frequently accompany *rpoB* resistance mutations. That is a price
worth paying for labels that mean what they say.

### 4.3 Lineage markers, and a bug that looked like a result

The first run of the attribution step discarded **96% of moxifloxacin isolates** as
multi-mutant. A 96% discard rate is not a finding, it is a symptom, and chasing it produced
the single most important correction in the project.

Several variants in these genes are **lineage markers**: polymorphisms fixed in large parts
of the global *M. tuberculosis* population that have nothing to do with drug resistance.
In this cohort *gyrA* E21Q is present in 99.9% of isolates and carries exactly the
background resistance rate, 16.3% against a 16.3% base. *katG* R463L is in 49.9% of
isolates at 55.9% resistance against a 49.0% base. Neither is a resistance determinant;
both were being counted as candidates, which made almost every isolate look multi-mutant.

Excluding the known lineage markers (*gyrA* E21Q, S95T, G247S, G668D; *katG* R463L;
*gyrB* M291I, S661T, P94L, A403S, G512R) from the **candidate count only** dropped the
moxifloxacin discard rate from 96.0% to 3.9% and the isoniazid rate from 27.8% to 2.3%.
Solo moxifloxacin isolates rose from 321 to 2,021.

Two safeguards keep this from being label-fitting. The marker list is taken from prior
literature rather than derived from these phenotypes, so it carries no information about
the outcome. And the markers are **retained as labelled negative controls** rather than
deleted.

Making that second safeguard real took specific care. A marker cannot be credited from a
solo isolate, since an isolate carrying both *katG* S315T and R463L cannot attribute
anything to R463L. But isolates carrying **zero** non-lineage candidates are a clean
experiment for exactly these variants, because the marker is then the only thing present.
Labelled that way, all five sit far below their cohort base rates, which is what a
non-resistance variant should do: *gyrA* E21Q is **2.7%** resistant across 5,451 control
isolates against a 16.3% base rate, and *katG* R463L is **11.2%** across 2,513 against a
49.0% base rate.

They are flagged `is_phylo_marker` and **excluded from model training**: they exist to be
checked, not learned from. They are also excluded from the Spearman correlations in
Figure 3, since five known-susceptible variants sitting far from the drug would inflate
every one of them.

After attribution: **4,474 solo isoniazid isolates** across 244 *katG* mutations,
**1,513 rifampicin** across 87 *rpoB* mutations, and **2,021 moxifloxacin** across 131
*gyrA* mutations.

### 4.4 Structural and language-model features

For every residue of each target gene, computed from the experimental structure:

- **Distance to the bound drug or cofactor**, as the minimum heavy-atom distance from the
  residue to the ligand.
- **Solvent accessibility** by the Shrake-Rupley algorithm, computed in the **full
  biological assembly** rather than the isolated chain. This matters: *rpoB* sits in a
  multi-subunit polymerase, and a residue buried at a subunit interface is exposed if you
  delete its neighbours. Relative accessibility uses the Tien et al. (2013) maxima.
- **Pocket membership and druggability**, from fpocket run on the isolated chain. Pocket
  rank 1 is the largest detected pocket. This assigned 392 of 717 *katG* residues, 621 of
  1,126 *rpoB* residues and 247 of 486 *gyrA* residues to a pocket.

PDB residue numbering does not match gene numbering, and reconciling the two was a real
step rather than a formality. For 5UH6 the *rpoB* chain is C and carries a **+6 offset**,
established by scanning candidate offsets and confirming two independent ways: the
L430 / D435 / H445 / S450 motif lands on the correct residue identities, and the chain C
residues lining rifampicin are exactly the known rifampicin resistance-determining region.

A second, independent feature block comes from **ESM-2** (650M parameters, Lin et al. 2023),
the protein language model family from Module 3. For each mutation it supplies a masked-marginal
log-likelihood ratio, `log P(mutant) - log P(wild type)` at that position (Meier et al. 2021),
plus the entropy of the position's residue distribution. The motivation is specific rather
than decorative: every structural feature above describes a **residue**, so it is identical
for all substitutions at one position, whereas the language model scores the **substitution**.

The same numbering gate applies, and it earned its place. Scored against the UniProt H37Rv
sequences, *katG*, *inhA* and *gyrA* matched the mutation table at 100% with no offset, while
*rpoB* matched at 4.6% until a **+6 offset** was applied, after which it matched at 100%.
That is the same +6 derived independently from PDB 5UH6 above, so the structural and
language-model branches confirm each other's numbering rather than assuming it. These scores
are precomputed once by `src/03b_plm_features.py` and committed as `results/plm_features.csv`,
so the rest of the pipeline runs without a deep learning stack, exactly as Module 5 consumes
precomputed CADD and REVEL scores.

### 4.5 Unit of analysis

Modelling is at the **mutation** level, not the isolate level. Isolate-level modelling is
degenerate here: *katG* S315T alone accounts for 4,091 of 4,474 solo isoniazid isolates,
91% of them, so an isolate-level model would mostly be measuring how often that one variant
appears. Classifying a mutation is also the actual clinical task, since a catalogue grades
mutations.

A mutation's label is resistant if more than half of its solo isolates measured resistant.
For the benchmark a mutation needs at least 3 solo isolates to receive a label, giving
**90 mutations, 50% of them resistance-associated**.

### 4.6 Feature blocks and models

| Block | Features |
|---|---|
| **Sequence** | position along the gene, BLOSUM62 substitution score, change in hydropathy, volume and charge, absolute changes, and log observed frequency |
| **Structure** | distance to drug, log distance, relative solvent accessibility, pocket rank, pocket druggability, membership of a top-3 pocket |
| **Language model** | ESM-2 masked-marginal log-likelihood ratio for the substitution, and entropy of the position's residue distribution |

Logistic regression as the interpretable baseline and a random forest (500 trees, minimum
leaf 2, balanced class weights) as the stronger learner. The design document left the
choice of stronger learner open; random forest was selected over gradient boosting because
with 90 training examples the variance reduction from bagging matters more than the bias
reduction from boosting, and it requires no tuning budget.

**Observed frequency is deliberately included as a sequence feature.** Common mutations are
both easier to predict and better structurally characterised, so a structural improvement
could be a disguised frequency effect. Including frequency on the sequence side means any
structural gain is measured *over and above* what frequency already explains.

### 4.7 Validation

**Validation 1, GroupKFold by mutation.** Five-fold cross-validation grouped so that no
mutation appears in both training and test. This is the leakage control from Module 11,
applied here because the same mutation appears in many isolates.

**Validation 2, leave-one-drug-out.** Train on two drug-target pairs, test on the third.
This is the strong test. The targets have different resistance mechanisms, so transfer
across them would mean the model learned structural rules rather than one binding site.
Isoniazid is held out as a drug, so its holdout set contains both *katG* and *inhA*.

**The deliverable evaluation.** For the reclassification prototype the split is clinical
rather than statistical: train **only** on mutations the catalogue already grades
confidently, then apply to the ones it returns U for. That is exactly the real situation.
The measured phenotypes of the uncertain mutations are never seen in training and are used
only to score the result. The minimum support here is relaxed to 2 solo isolates, since
the uncertain set is rare by construction, giving **70 training mutations and 80 held-out
uncertain mutations, of which 16 are genuinely resistance-causing**.

The deployment model **drops the frequency feature entirely**. At deployment every target
mutation is rare, so a frequency feature would be asked to extrapolate outside its training
range exactly where it matters most. Frequency stays in the methods comparison, where its
job is to prove the structural gain is real, and leaves the prototype, where it would only
cause harm.

## 5. Controls, positive and negative

Before asking whether the model can grade mutations the catalogue cannot, it is worth
checking that it can grade the ones everybody already knows. The project carries controls
in both directions, and script `08_positive_controls.py` reproduces all of them.

**Negative controls** are the five lineage markers from Section 4.3: variants known not to
cause resistance, which the pipeline must not flag, and does not.

**Positive control 1, the structural pipeline.** Every canonical resistance position lands
beside its drug without being told to: *katG* S315 at 2.55 A, *inhA* I21, S94 and I194 at
2.78, 3.48 and 2.94 A, *rpoB* S450 and H445 at 2.64 and 3.12 A, *gyrA* A90 and D94 at 2.69
and 5.11 A. Section 6.2 shows this in full.

**Positive control 2, the labels.**

Of 56 mutations with at least 3 solo isolates that the catalogue grades R or S, the
measured majority phenotype agrees **87.5%** of the time. The disagreements are
asymmetric and in the reassuring direction: of 9 catalogue-S mutations, **zero** measured
resistant, while of 47 catalogue-R mutations, 7 measured susceptible. The catalogue is
conservative. It does not call something susceptible that turns out to be resistant; it
sometimes calls something resistant that is not.

That asymmetry is exactly the behaviour you want from a clinical catalogue, and it also
sets the bar for this project. The danger in the uncertain set is the opposite error, and
it is the one current practice makes by default.

**Positive control 3, the model itself.** The strict test. Each of twelve textbook
resistance mutations was **removed from training entirely**, the model refitted, and that
mutation then predicted from structure and chemistry alone, with no frequency feature. The
list was taken from prior literature, not from how well the model happened to score them.

**Nine of twelve were recovered.** *inhA* I21T and I194T scored 0.94 and 0.92, *rpoB* S450L
0.90, *gyrA* D94G 0.76, *katG* S315T 0.52. The three failures are all in *rpoB*: D435V at
0.37, H445Y at 0.32 and H445D at **0.03**, despite all three being over 96% resistant.

That failure is informative, and it exposes a limitation nothing else in this report would
have caught. **The structural features are properties of a residue, not of a substitution.**
Distance, solvent accessibility and pocket membership are identical for every amino acid
change at the same position, so when a position is *mixed*, structure is silent and the
sequence block must carry the whole decision. *rpoB* position 445 is the extreme case:

| Substitution | Solo isolates | Measured resistant | Distance | Buried |
|---|---|---|---|---|
| H445C, H445D, H445G, H445L, H445R, H445Y | 7 to 165 each | 75% to 100% | **3.12 A** | **yes** |
| H445N, H445S | 25, 4 | **20%, 25%** | **3.12 A** | **yes** |

Eight substitutions, identical structural features, opposite phenotypes. Six of the twelve
positions carrying more than one observed substitution are mixed in this way, covering 18%
of the modelled mutations, and *rpoB* holds half of them. That is precisely why the three
missed controls are all *rpoB*, and it is a sharper statement of where the method's
resolution ends than "precision is 0.33". Section 6.7 implements the obvious fix for it,
with a result that is worth reading before assuming the fix is easy.

## 6. Results

### 6.1 The uncertainty burden is small in percentage and large in consequence

![**Figure 1.** Left: the share of quality-filtered isolate-drug pairs the CRyPTIC v1.31 catalogue returns U for. Right: among the uncertain pairs covered by a solo-attributable mutation in the modelled gene, the measured resistance rate, with the number of covered pairs inside each bar. A low uncertainty rate is not the same as a low-risk uncertainty rate.](figures/fig2_catalogue_uncertainty.png)

Across 29,314 quality-filtered isolate-drug pairs the catalogue returns U for **1,553,
5.3%**. Per drug: isoniazid 527 (4.8%), rifampicin 293 (2.8%), moxifloxacin 733 (9.0%).

Five percent sounds manageable. The number that matters is what those pairs actually were:
**23.0% of them measured resistant.** Every one of those is a patient whose isolate the
catalogue could not grade and whom current practice would have treated as susceptible.

The per-drug breakdown is where the clinical picture separates. Among the uncertain pairs
this project can reach, **41.3% of isoniazid pairs measured resistant**, against 14.0% for
moxifloxacin and **3.6% for rifampicin**. These three numbers describe three different
clinical situations under one label. Isoniazid uncertainty is close to a coin flip, which
is the worst possible thing for a default-to-susceptible policy. Rifampicin uncertainty is
nearly always genuinely benign.

That spread is itself a finding about **catalogue maturity**. Rifampicin resistance is
dominated by a short, well-characterised stretch of *rpoB*, so by the time a rifampicin
mutation is uncertain it is usually uncertain because it does nothing. Isoniazid resistance
is distributed across a large enzyme with many ways to break it, so its long tail is still
full of real resistance determinants waiting to be catalogued.

**Coverage, stated plainly.** Only **771 of the 1,553 uncertain pairs (49.6%)** carry a
solo-attributable mutation in a gene whose structure is modelled here. Roughly half of the
clinical problem is outside this prototype's reach, and Section 8 returns to it.

Adding *inhA* was expected to help here and **barely did**, moving coverage from 48.7% to
49.6%. The reason is worth stating because it is mechanistic rather than incidental: the
dominant *inhA* resistance route is a mutation in its **promoter**, which raises how much
InhA the cell makes so that the drug cannot inhibit it all. A promoter mutation changes
expression, not shape, so there is no residue to measure and a structural method cannot
reach it however good the structure is. Only coding *inhA* changes entered, and they are
rare: 140 solo isolates across 19 mutations.

### 6.2 Structural features land where biology says they should

A sanity check before any modelling. The structural pipeline knows nothing about which
residues matter; it measures every residue the same way. If it is working, the famous
resistance positions should stand out on their own.

| Residue | Known role | Distance to drug | In a pocket |
|---|---|---|---|
| *katG* S315 | The dominant isoniazid resistance position worldwide | **2.55 A** from heme | pocket #2 |
| *inhA* I21 | Common isoniazid resistance position | **2.78 A** from the adduct | pocket #2 |
| *inhA* S94 | Classic *inhA* resistance position | **3.48 A** from the adduct | pocket #7 |
| *inhA* I194 | Common isoniazid resistance position | **2.94 A** from the adduct | pocket #2 |
| *rpoB* S450 | The dominant rifampicin resistance position | **2.64 A** from rifampicin | interface |
| *rpoB* H445 | Second most common rifampicin position | **3.12 A** from rifampicin | interface |
| *gyrA* A90 | Common fluoroquinolone resistance position | **2.69 A** from moxifloxacin | interface |
| *gyrA* D94 | Most common fluoroquinolone resistance position | **5.11 A** from moxifloxacin | interface |
| *katG* R463 | **Lineage marker, not resistance** | **52.28 A** from heme | pocket #17 |

Every known resistance position is within about 5 A of its drug. The negative control sits
52 A away. The pipeline is measuring what it claims to measure.

The three *inhA* rows are the first evidence for Section 6.4. All three canonical *inhA*
resistance positions hug the activated drug, exactly as the rifampicin and moxifloxacin
positions hug theirs, and nothing in the pipeline was told that *inhA* is a binding
target.

### 6.3 Structure adds real predictive signal

![**Figure 2.** Random forest AUC by feature block, with single blocks in grey and combinations in colour. Left: pooled across all three drugs under five-fold cross-validation grouped by mutation, so no mutation appears in both train and test (90 mutations). Right: leave-one-drug-out, training on two targets and testing on the third. The dashed line is chance.](figures/fig3_model_comparison.png)

Pooled, with grouped cross-validation, random forest AUC by block:

| Feature block | AUC | Average precision |
|---|---|---|
| Sequence only | 0.694 | 0.732 |
| Structure only | 0.816 | 0.796 |
| Language model only | 0.710 | 0.752 |
| **Sequence + structure (deployed)** | **0.821** | **0.776** |
| Sequence + structure + ESM-2 | 0.834 | 0.787 |

Structure alone beats sequence alone by a wide margin, and the combination is best. Since
sequence here includes observed frequency, this is a structural gain over and above what
frequency explains.

Feature importances make the same point directly. Across all fourteen features, the two
distance features are ranked first and second and together account for **31.5%** of total
importance, while observed frequency accounts for **7.0%**. The structural block carries
52.1% of importance from 6 of 14 features. The model is not re-deriving a frequency prior
and calling it structure.

The leave-one-drug-out results are where the story stops being uniform:

| Held out | Sequence | Structure | Both |
|---|---|---|---|
| Rifampicin / *rpoB* | 0.496 | 0.750 | **0.778** |
| Moxifloxacin / *gyrA* | 0.744 | 0.847 | **0.900** |
| Isoniazid / *katG* + *inhA* | 0.702 | 0.668 | **0.752** |

Structural rules learned on two drugs transfer to a third. Isoniazid is the weakest, and
that number **rose from 0.622 to 0.752 when *inhA* was added**, because isoniazid's holdout
set now contains a gene the method can actually predict. The drug that was hardest to
transfer to is partly hard for a reason that is now identified and quantified rather than
mysterious.

Note also that sequence-only on held-out rifampicin is **0.496, no better than chance**.
Sequence features do not transfer across targets at all. Structure does.

### 6.4 The central finding: distance works where the drug binds, and the control is within one drug

![**Figure 3.** Measured resistance against distance from the mutated residue to the bound drug or cofactor, faceted by target, for every mutation with at least 2 solo-attributable isolates. Marker area scales with support; hollow markers are the labelled lineage-marker controls, which are shown but excluded from the correlations. The x axis is shared so the panels are directly comparable. The three direct-binding targets come first and the prodrug activator last. The two isoniazid panels share a drug and differ only in the protein's relationship to it.](figures/fig1_distance_vs_resistance.png)

| Drug / target | Relationship to the drug | Spearman rho | p | Resistant < 5 A | Resistant > 15 A |
|---|---|---|---|---|---|
| Rifampicin / *rpoB* | binds the protein | **-0.75** | 3e-08 | 69% (n = 22) | **0%** (n = 11) |
| Moxifloxacin / *gyrA* | binds the protein-DNA complex | **-0.51** | 0.003 | 54% (n = 4) | 7% (n = 21) |
| Isoniazid / *inhA* | **activated** drug binds it | **-0.66** | 0.051 | **91%** (n = 5) | no residues reach 15 A |
| Isoniazid / *katG* | **activates** the prodrug | -0.32 | 0.017 | 77% (n = 7) | **53%** (n = 24) |

The pattern is not "two drugs work and one does not". It is that **distance predicts
resistance wherever the drug physically binds the protein, and only there**, and isoniazid
appears on both sides of that line.

For rifampicin the relationship is close to deterministic: of eleven *rpoB* mutations more
than 15 A from the drug, **not one** causes resistance. Moxifloxacin is nearly as clean.
For *katG*, being far from the heme tells you essentially nothing, because over half of
distant *katG* mutations cause resistance anyway.

**The explanation is mechanistic.** Isoniazid is a prodrug. KatG does not bind it as an
inhibitor; it is the catalase-peroxidase that oxidises isoniazid into the species that
kills the cell. Break KatG anywhere and the drug is never switched on, so a mutation that
destabilises the fold from hundreds of residues away works as well as one in the active
site. There is no binding interface to measure a distance from, because the drug is a
**substrate** rather than a ligand.

#### The control, and why it closes the obvious objection

The obvious objection is that isoniazid might differ for reasons unrelated to prodrug
activation: worse data, a worse structure, a stranger protein. *inhA* answers that, being
the **second isoniazid gene** and the thing the activated drug binds. The prediction was
recorded in advance as a falsifiable test in the design document: distance should work for
*inhA* even though it fails for *katG*, both being isoniazid genes measured on the same
isolates by the same code.

It holds. The cleanest way to see it is near against far, counting mutations whose
measured majority phenotype is resistant:

| Gene | Relationship | Within 5 A | Beyond 10 A |
|---|---|---|---|
| *rpoB* | binds | 14/22 | **0/14** |
| *gyrA* | binds | 3/4 | **1/21** |
| *inhA* | binds | **5/5** | **1/4** |
| *katG* | activates | 5/7 | **20/36** |

***katG* is the only gene in which distant mutations cause resistance.** Every *inhA*
mutation within 5 A is resistance-causing and only one of four beyond 10 A is; Fisher's
exact test on that split gives p = 0.048. Pooling the three binding targets against the
activator makes the contrast plainest: pooled, the binding targets give rho = **-0.704**
(p = **3.2e-13**) with **1 of 33** mutations beyond 15 A resistant, against **11 of 24**
for *katG*.

**Stated honestly, *inhA* alone is suggestive rather than conclusive.** Nine mutations,
rho = -0.66, p = 0.051, borderline. InhA is also small, 269 residues with a centrally bound
ligand, so almost none of its residues reach 15 A and it cannot probe the far regime as
*katG* can. What is conclusive is the contrast, not *inhA* alone: a within-drug comparison
splitting exactly along the mechanistic line, in the direction predicted in advance.

#### The rule

This reframes the weak isoniazid transfer in Section 6.3. It is not a data-quality failure,
and more isoniazid data would not fix it. It is the correct behaviour of a distance-based
feature applied to a protein where distance is not the operative variable, and it
generalises into a rule that can be applied **before** running the method:

> Structure-based resistance triage should be expected to work for proteins the drug
> binds, and should not be expected to work for enzymes that activate a prodrug. The
> drug's mechanism of action tells you which case you are in, in advance, without needing
> any data.

Note the rule is about the **protein's relationship to the drug**, not about the drug. The
same drug can sit on both sides of it, and in isoniazid's case it does.

A method that works on average for unexplained reasons is a benchmark. A method with a
stated domain of applicability and a mechanistic reason for its boundary is something a
laboratory can decide whether to adopt. One caveat on scope: the rule rests on **one**
prodrug activator, since *inhA* strengthens the binding-target side of the comparison and
not the activator side. Section 9 names the test that would fix that.

### 6.5 The deliverable: triaging the mutations the catalogue cannot call

![**Figure 4.** ROC on the 80 held-out catalogue-uncertain mutations, 16 of which are genuinely resistance-causing. Three models are shown: sequence only, the deployed sequence plus structure, and the ESM-2
extension that is reported but not deployed (Section 6.7). All were trained only on
catalogue-confident mutations and never saw these phenotypes. Current practice, treating every uncertain call as susceptible, sits at the origin and catches none of the 16.](figures/fig4_uncertain_roc.png)

Trained on 70 catalogue-confident mutations and applied to 80 the catalogue returns U for:

| Model | AUC on the uncertain set | Average precision |
|---|---|---|
| Sequence only | 0.682 | 0.322 |
| **Sequence + structure** | **0.758** | **0.437** |

The structural gain survives the realistic split. Against a baseline that catches nothing
by construction, the comparison at a working threshold:

| Threshold | Flagged | Caught (of 16) | Missed | False alarms | Precision |
|---|---|---|---|---|---|
| 0.30 | 48 | 14 | 2 | 34 | 0.29 |
| 0.40 | 44 | 13 | 3 | 31 | 0.30 |
| **0.50** | **36** | **12** | **4** | **24** | **0.33** |
| 0.60 | 29 | 11 | 5 | 18 | 0.38 |
| 0.70 | 20 | 9 | 7 | 11 | 0.45 |
| Current practice | 0 | **0** | **16** | 0 | n/a |

At a 0.5 threshold the prototype flags 36 of 80 uncertain mutations and catches **12 of
the 16** that genuinely cause resistance. Current practice catches zero. Loosening the
threshold to 0.30 catches **14 of 16**, at the cost of 34 false alarms.

The per-drug breakdown follows the mechanism finding and the maturity finding exactly.
Isoniazid contributes 12 of the 16 true positives, all in *katG*, and the model catches 9
of them. Moxifloxacin contributes 4 and the model catches 3. Rifampicin contributes
**none**: all 12 of its uncertain mutations are genuinely susceptible, which is consistent with a mature
catalogue whose remaining uncertainty is benign, and which means the prototype cannot be
meaningfully evaluated on rifampicin at all.

Each prediction carries a readable reason. Two examples from the top of the table:

| Mutation | p(resistant) | Measured | Reason given |
|---|---|---|---|
| *katG* W91R | 0.99 | 1.00 | 6.8 A from heme; buried; pocket #2 |
| *gyrA* D94H | 0.92 | 0.73 | 5.1 A from MXF; partly exposed |

*gyrA* D94H is the clearest success. Position 94 is the most common fluoroquinolone
resistance position in the world, but this particular substitution to histidine was below
the catalogue's confidence threshold. Thirty solo isolates carry it and 73% measured
resistant. The model assigns it 0.92 on structural grounds alone: 5.1 A from the drug, a
non-conservative substitution at a known interface.

Only one *inhA* mutation reaches the uncertain set, and it is genuinely susceptible, so
*inhA*'s contribution to this report is scientific rather than operational.

### 6.6 Where it fails, volunteered

**The worst false positive is *katG* G234R**, predicted 0.98 and measured 0% resistant
across 3 solo isolates. It is 7.3 A from the heme, buried, and glycine to arginine is
about as non-conservative as substitutions get: the smallest residue replaced by a large
charged one, in a buried position. Every structural signal says this should break the
protein. It does not. Either the fold tolerates it in a way a static structure cannot
show, or 3 isolates is too thin a measurement to trust. Both are plausible and the data
cannot separate them.

**The four missed resistance mutations** are *katG* N596T, *katG* G279D, *katG* R145P and
*gyrA* A288D. All four have exactly 2 solo isolates, and all four sit far from the drug,
at 37.6 A, 10.0 A, 11.0 A and 25.4 A. Three are in *katG*, which is precisely where
Section 6.4 says distance should fail. The model's failures are concentrated where the
mechanism analysis predicts they will be, which is a coherent failure mode rather than a
random one.

### 6.7 The obvious fix for the blind spot, and why it is not deployed

Section 5 ends by naming the fix: a feature that depends on which amino acid arrived,
not just on where it landed. ESM-2 is exactly that feature, so it was implemented and
measured rather than left as a suggestion. On its own it reaches AUC 0.710, beating the
sequence block. Added to the deployed features it improves every aggregate number:

| Model | Pooled CV AUC | Uncertain-set AUC | Uncertain-set AP | Positive control 3 |
|---|---|---|---|---|
| **Sequence + structure (deployed)** | **0.821** | **0.758** | **0.437** | **9 of 12** |
| Sequence + structure + ESM-2 | 0.834 | 0.777 | 0.460 | **7 of 12** |

It is not deployed, and the reason is the last column. Adding ESM-2 loses two canonical
mutations the deployed model recovers: *katG* S315T falls from 0.52 to 0.45 and *gyrA*
A90V from 0.62 to 0.46. It also failed to rescue any of the three *rpoB* misses it was
added to fix, which was the stated prediction. Leave-one-drug-out slipped on all three
drugs as well, by 0.013 to 0.050 AUC.

The explanation is mechanistic rather than statistical, and it generalises. **A protein
language model scores how much a substitution perturbs the protein. A resistance mutation
is one that preserves function while excluding the drug.** Those are different quantities,
and at the canonical sites they point in opposite directions. ESM-2 assigns *katG* S315T a
log-likelihood ratio of **-0.73**, essentially unremarkable, and ESM-2 is right: S315T is
structurally well tolerated, which is precisely why it is the commonest resistance mutation
in tuberculosis. A loss-of-function predictor is being asked for a gain-of-resistance
prediction, and the two come apart exactly where it matters most.

Average ranking improved and recognition of the known mechanisms got worse. Positive
control 3 exists to detect that trade, so it decides it. The negative result is reported
here rather than discarded, and it is a more useful finding than the 0.019 AUC would have
been.

## 7. What this means in practice

**The output is triage, not a verdict.** At a 0.5 threshold, precision is 0.33: roughly
two false alarms for every true one. That is poor as a diagnostic and perfectly reasonable
as a **prioritisation tool for confirmatory phenotypic testing**. The realistic deployment
is a laboratory holding hundreds of uncertain isolates and a limited budget for culture-
based drug susceptibility testing. Ranking that queue so the mutations most likely to
matter are tested first is a real operational gain, and the cost of a false alarm in that
setting is one extra culture rather than one wrong prescription.

Framed that way the asymmetry is correct: a miss means a patient on a failing drug, a
false alarm means a plate.

**It is a catalogue accelerant, not a catalogue replacement.** The gap this fills is
temporal. A mutation is uncertain because the world has not yet accumulated enough
observations of it, and eventually it will. Structural prediction offers a principled
guess in the interim, and more usefully, it tells you which observations to go and get.

**It carries its own domain of applicability, and the unit is the gene, not the drug.**
The method should be deployed on proteins the drug binds, *rpoB*, *gyrA*, *inhA*, and by
extension *embB*, *pncA* and *rrs*, and should not be relied on for prodrug activators such
as *katG* and *ethA*. This is knowable before any data is collected.

The *inhA* result sharpens this. Because isoniazid has both an activator and a binding
target, "is this drug suitable for structural triage?" is the wrong question; the right one
is **"is this gene a binding target for this drug?"**, and for one drug the answer can
differ gene by gene. A deployment would route each gene separately rather than enabling the
method per drug.

That said, the uncomfortable fact stands: isoniazid is where the uncertain calls are most
dangerous (41.3% resistant), and the gene carrying almost all of that danger is *katG*,
the one gene the method handles worst. All 12 isoniazid true positives in the uncertain
set are in *katG*. Being able to explain why does not make the prototype better at them.

## 8. Limitations

Stated in order of how much they constrain the conclusions.

1. **Coverage is 49.6%.** Only 771 of 1,553 uncertain pairs involve a mutation in a
   modelled gene. Adding *inhA* moved this by less than one point, because the dominant
   *inhA* resistance route is a **promoter** mutation that changes how much protein is made
   rather than its shape. There is no residue to measure, so no structural method can reach
   it. The remainder sit in *ahpC*, *rpoC* and elsewhere. About half the clinical problem
   is untouched, and part of that half is untouchable by this class of method.

2. **Precision is low**, 0.33 at the working threshold, which is why the framing throughout
   is triage. A clinically deployable version would need either better features or a
   higher-confidence operating point with correspondingly lower recall.

3. **Rifampicin cannot be evaluated.** Its uncertain set contains zero true positives, so
   for one of three drugs the deliverable's central claim is untestable. The RIF result
   in this report is really a statement about catalogue maturity, not about the model.

4. **Support is thin.** The reclassification set requires only 2 solo isolates per
   mutation, so individual measured fractions are noisy, and all four missed positives sit
   at that minimum. A 2-isolate "measured 100% resistant" is two observations. The same
   caution applies to *inhA*, where the whole distance analysis rests on 9 mutations and
   p = 0.051.

5. **One static structure per target.** No conformational ensemble, no molecular dynamics,
   no free-energy calculation. Resistance mutations that act through dynamics or stability
   rather than geometry are invisible to these features, which is very likely part of why
   *katG* resists prediction. These were explicit non-goals given five days.

6. **One prodrug activator, one organism.** Adding *inhA* made this a comparison of three
   binding targets against one activator, and supplied a within-drug control that removes
   the "isoniazid is just different" objection. It did not add a second **activator**, so
   the rule still rests on a single example of the case it predicts will fail. Section 9
   names the test that would fix this.

7. **Structure cannot resolve different substitutions at the same position.** Distance,
   accessibility and pocket membership describe the residue, so every change at *rpoB* 445
   receives identical structural input while the measured phenotypes differ. Positive
   control 3 found this; 18% of the modelled mutations sit at such mixed positions.
   **This limitation stands after an attempt to remove it.** Section 6.7 adds ESM-2
   substitution scores, which are substitution-level by construction. They raise every
   aggregate metric and still fail to recover the three *rpoB* controls, while costing two
   others, because a language model scores perturbation and resistance requires preserved
   function. The fix is therefore not a sequence model but a mechanism-aware one: predicted
   change in drug-binding affinity for the specific substituted residue, which is a
   different and harder computation.

8. **The 90-mutation benchmark is small.** Grouped cross-validation on 90 examples gives
   AUC estimates with wide confidence intervals. The leave-one-drug-out results are the
   more trustworthy half of Section 6.3 precisely because they are harder. Adding *inhA*
   moved the pooled figure from 0.855 to 0.821 and the deliverable from 0.772 to 0.758;
   at this sample size those differences are noise, and they are reported rather than
   selected against.

## 9. What I would do next

**Handle promoter and expression variants, which is where the coverage actually is.**
Adding *inhA* raised coverage by less than one point, and the reason is instructive: the
major *inhA* resistance route is a promoter mutation, and roughly half of all uncertain
pairs involve variants with no residue to measure. Reaching them needs a different kind of
feature entirely, something about expression rather than shape. *ahpC* and *rpoC* are the
remaining coding genes and are worth adding, but they will not close the gap on their own.

**Confirm the rule with a second prodrug activator.** This is the most important next step,
because the rule currently rests on one example of the failing case. Ethionamide is
activated by EthA, exactly as isoniazid is by KatG. The rule predicts distance-based
features should fail for *ethA* too. If they do not, the mechanistic account is wrong. That
is the cleanest falsification test available and it should be run first.

**Score the substitution against the drug, not against the protein.** Section 6.7 showed
that a general-purpose sequence model is the wrong tool, because it measures perturbation
rather than retained function. The targeted version is to thread each substituted residue
back into the drug-bound structure and estimate the change in binding affinity directly.
That is substitution-level and mechanism-aware at once, and it is the single change most
likely to move the *rpoB* controls.

**Replace distance with stability.** The *katG* failure points directly at the fix. A
predicted change in folding free energy, from FoldX or a learned predictor, would capture
loss-of-function anywhere in the protein, which is exactly the mechanism distance cannot
see. I would expect this to help *katG* substantially and the binding targets marginally,
and that asymmetry would be a strong confirmation of the mechanistic account.

**Stop imputing missing structure.** Fifteen of the 80 uncertain mutations have no
structural data, the model fills them with the training median, and not one of them is
resistance-causing. Treating missing structure as missing would remove several false alarms
at no cost to recall. See the appendix.

**Calibrate properly.** The probabilities are used as a ranking, and reported as a
ranking, but a deployed triage tool should have calibrated probabilities so that a
laboratory can set a threshold against its own testing budget.

## 10. Conclusion

An established tuberculosis resistance catalogue declines to call 5.3% of isolate-drug
pairs, and 23.0% of those pairs are genuinely resistant, including 41.3% of the isoniazid
pairs this project can reach. Current practice treats all of them as susceptible.

Protein structure carries real information about those cases. Adding structural features
raises random forest AUC from 0.694 to 0.821 under cross-validation grouped by mutation,
with distance to the drug the most important feature and observed frequency well behind
it. On the clinically honest split, training only on catalogue-confident mutations and
applying to the uncertain ones, structure raises AUC from 0.682 to 0.758 and the prototype
catches 12 of the 16 resistance-causing mutations that current practice catches none of.

The information is not uniformly available, and the pattern in its availability is the
result worth carrying away. **Distance to the drug predicts resistance wherever the drug
physically binds the protein, and only there.** It does so almost deterministically for
*rpoB*, strongly for *gyrA*, and strongly again for *inhA*. It fails for *katG*, because
KatG activates a prodrug rather than binding one and can therefore be disabled from
anywhere in the protein.

The decisive evidence is that isoniazid sits on **both** sides of that line. *katG*
activates the drug and *inhA* binds its activated form, and the two split exactly as
predicted, on the same isolates and through the same code. Across the three binding targets
only 1 of 33 mutations more than 15 A from the drug causes resistance; for *katG* it is 11
of 24. The boundary is therefore a property of the protein's relationship to the drug, not
an artifact of one dataset, and the drug's mechanism tells you which side you are on before
any data is collected.

Three things this does not do belong beside that. Half the clinical problem is out of
reach, much of it permanently, because promoter and expression variants have no residue to
measure. The rule still rests on one example of the failing case. And the obvious
substitution-level fix, a protein language model, raised every aggregate score while losing
two canonical mutations, because it scores perturbation where resistance requires preserved
function.

For targets on the right side of the boundary, structure can grade mutations that frequency
cannot, which is exactly the long tail where catalogues fail and where patients are treated
on a default rather than on evidence.

## References

CRyPTIC Consortium. A data compendium associating the genomes of 12,289 *Mycobacterium
tuberculosis* isolates with quantitative resistance phenotypes to 13 antituberculosis
drugs. *PLoS Biology* 20(8):e3001721, 2022.

Tien MZ, Meyer AG, Sydykova DK, Spielman SJ, Wilke CO. Maximum allowed solvent
accessibilities of residues in proteins. *PLoS ONE* 8(11):e80635, 2013.

Le Guilloux V, Schmidtke P, Tuffery P. Fpocket: an open source platform for ligand pocket
detection. *BMC Bioinformatics* 10:168, 2009.

Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. Lysozyme and
insulin. *Journal of Molecular Biology* 79(2):351-371, 1973.

Bertrand T, Eady NAJ, Jones JN, et al. Crystal structure of *Mycobacterium tuberculosis*
catalase-peroxidase. *Journal of Biological Chemistry* 279(37):38991-38999, 2004. PDB 1SJ2.

Lin W, Mandal S, Degen D, et al. Structural basis of *Mycobacterium tuberculosis*
transcription and transcription inhibition. *Molecular Cell* 66(2):169-179, 2017. PDB 5UH6.

Blower TR, Williamson BH, Kerns RJ, Berger JM. Crystal structure and stability of
gyrase-fluoroquinolone cleaved complexes from *Mycobacterium tuberculosis*. *PNAS*
113(7):1706-1713, 2016. PDB 5BS8.

Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein
structure with a language model. *Science* 379(6637):1123-1130, 2023. ESM-2.

Meier J, Rao R, Verkuil R, Liu J, Sercu T, Rives A. Language models enable zero-shot
prediction of the effects of mutations on protein function. *NeurIPS* 34, 2021.

The UniProt Consortium. UniProt: the universal protein knowledgebase in 2023. *Nucleic
Acids Research* 51(D1):D523-D531, 2023. Accessions P9WIE5, P9WGR1, P9WGY9, P9WG47.

World Health Organization. Catalogue of mutations in *Mycobacterium tuberculosis* complex
and their association with drug resistance, second edition. Geneva, 2023.

## Appendix: the top of the reclassification table

The 7 highest-ranked of the 80 catalogue-uncertain mutations, as the prototype emits them.
"Measured" is the fraction of that mutation's solo-attributable isolates that tested
resistant, and was never seen during training. "Correct" marks a prediction above the 0.5
threshold that the measurement confirms. The full 80-row table is
`results/reclassification_table.csv`.

| Drug | Mutation | Solo | p(res.) | Measured | Correct | Structural reason given |
|---|---|---|---|---|---|---|
| INH | *katG* W91R | 2 | 0.99 | 1.00 | **yes** | 6.8 A from heme; buried; pocket #2 |
| INH | *katG* G234R | 3 | 0.99 | 0.00 | no | 7.3 A from heme; buried |
| MXF | *gyrA* S536R | 2 | 0.97 | 0.00 | no | non-conservative substitution |
| INH | *katG* Y98C | 2 | 0.96 | 1.00 | **yes** | 6.8 A from heme; buried; pocket #2 |
| RIF | *rpoB* S493W | 2 | 0.96 | 0.00 | no | 8.3 A from RIF; buried |
| INH | *katG* Y413H | 4 | 0.95 | 0.25 | no | 9.4 A from heme; buried; pocket #3 |
| MXF | *gyrA* D94H | 30 | 0.92 | 0.73 | **yes** | 5.1 A from MXF; partly exposed |

Two things read off directly. The successes cluster in *katG* 91 to 232, the stretch
lining the heme pocket: a prodrug activator resists gene-wide structural prediction, yet
its active-site residues do not. And the clearest avoidable failure is imputation. Fifteen
of the 80 uncertain mutations have **no structural data at all**, all in *gyrA* past the
region resolved in 5BS8; the model fills them with the training median, and *gyrA* S536R
rides that into the top three despite measuring 0.00. None of the fifteen is
resistance-causing, so treating missing structure as missing would drop several false
alarms at no cost to recall.
