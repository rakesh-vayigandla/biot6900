# Structure-Informed Triage of Uncertain Tuberculosis Resistance Mutations

## When a drug-resistance catalogue says "I don't know", the protein structure often does

Rakesh Vayigandla · BIOT 6900, AI-Powered Biotech Workflows · Capstone · December 2026

---

## 1. The problem, and why it is a problem for patients

Tuberculosis kills more people than any other single infectious agent, and almost all of
those deaths are preventable, because the disease is curable with drugs that have existed
for decades. What makes it lethal is giving the wrong ones. A patient started on a drug
their infection is already resistant to stays infectious, transmits, and accumulates
further resistance while the clock runs.

The old way to choose correctly was to grow the organism in the presence of each drug and
see what happened. *Mycobacterium tuberculosis* doubles roughly once a day, so that answer
arrives in weeks, and treatment cannot wait weeks. The field has therefore been moving
decisively toward choosing therapy from a sequencing read. The World Health Organization
now endorses sequencing-based resistance prediction, and the mechanism is a **catalogue**:
a lookup table mapping each observed mutation to a phenotype, R for resistant or S for
susceptible. Sequence the isolate, look up its mutations, prescribe accordingly. The
answer arrives in days rather than weeks.

The catalogue has a hole in it, and the hole is structural rather than incidental. A
catalogue can only grade a mutation it has observed often enough to be confident about.
Resistance mutations are drawn from a long tail: a handful are extremely common, and
hundreds are each seen a few times worldwide. For everything in that tail the catalogue
returns a third value, **U, uncertain**, meaning it declines to call.

What happens next is the part that matters. In practice an uncertain call is treated as
susceptible, because you have to prescribe something and the catalogue has given you no
reason not to use the first-line drug. That default is a decision disguised as an absence
of one, and it is wrong whenever the uncertain mutation is in fact a resistance mutation.

This is the variant-of-uncertain-significance problem familiar from clinical genetics,
with two differences that make it more tractable and more urgent. More urgent, because the
consequence is not an adjusted risk estimate but a drug that does not work in a patient
with an airborne, lethal, treatable infection. More tractable, because for tuberculosis we
can actually obtain the ground truth. The CRyPTIC consortium has published measured minimum
inhibitory concentrations for 12,287 isolates, including thousands whose mutations the
catalogue cannot grade. Those measurements are the answer key the catalogue does not have.

So the question this project asks is:

> **For the isolate-drug pairs an established catalogue calls uncertain, does the protein
> structure contain enough information to predict the measured phenotype?**

The intuition behind reaching for structure is simple. A catalogue is a frequency
argument: this mutation has been seen often enough alongside resistance that we believe
the association. Structure is a mechanistic argument: this residue sits against the drug
molecule, and replacing it with something bigger and differently charged should disrupt
binding. The mechanistic argument does not need the mutation to be common. That is
precisely the property required for the long tail, which is where the catalogue fails by
construction.

## 2. What this project delivers

Two things, deliberately coupled.

**A decision-support prototype.** A ranked reclassification table for the mutations the
catalogue cannot call, each carrying a predicted phenotype, a probability, and the
structural reason behind the prediction, so that a clinician or a laboratory can see
*why* the model flagged it rather than being asked to trust a number.

**The methods evidence underneath it.** A head-to-head comparison of sequence features
against structural features, under two validation schemes, so that the question "does
structure actually do the work here?" is answered with a measurement rather than a claim.
This matters because a prototype that performs well tells you nothing about which part of
it was load-bearing, and because the honest answer turned out to be more interesting than
a uniform yes.

Everything runs end to end from pinned dependencies; the repository README gives the
commands.

## 3. Data

All sources are openly available with no access agreement, verified on 2026-12-12.

| Source | What it supplies | Size |
|---|---|---|
| `CRyPTIC_reuse_table_20240917.csv` | 12,287 isolates, binary phenotype, MIC and quality grade for 13 drugs | 5.1 MB |
| `MUTATIONS_GPI.csv.gz` | Per-isolate mutations with gene, amino acid change, position, synonymy and QC flags | 261 MB |
| `PREDICTIONS.csv.gz` | CRyPTIC v1.31 catalogue calls per isolate-drug pair, values R / S / **U** | 29 MB |
| RCSB PDB | 1SJ2 (KatG, heme bound), 5UH6 (RNA polymerase complex, rifampicin bound), 5BS8 (DNA gyrase complex, moxifloxacin bound) | small |

The `PREDICTIONS` table is what makes the project possible without reproducing an external
catalogue: it carries CRyPTIC's own per-isolate R/S/U calls, so the uncertain set is
defined by the catalogue itself rather than by my reconstruction of it. The join key
`UNIQUEID` is identical in format across all three tables.

### Drug-target pairs

Three drugs were chosen, and the choice was made on mechanism rather than convenience.

| Drug | Target gene | Structure | Resistance mechanism |
|---|---|---|---|
| Isoniazid (INH) | *katG* | 1SJ2, heme bound | Enzyme **activates** the prodrug |
| Rifampicin (RIF) | *rpoB* | 5UH6, rifampicin bound | Drug **binds** the protein directly |
| Moxifloxacin (MXF) | *gyrA* | 5BS8, moxifloxacin bound | Drug binds the **protein-DNA complex** |

Three different mechanisms were deliberate. A structural signal that holds across all
three cannot be an artifact of one binding site. As Section 6.4 shows, the signal did not
hold across all three, and the way it failed is the most useful result in this report.

Each structure has its drug or cofactor physically present in the crystal, which is what
makes "distance to the drug" a measurable quantity rather than a docking estimate.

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
*rpoA* and *rpoC*; for moxifloxacin *gyrA* and *gyrB*. Candidates are nonsynonymous coding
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
the outcome. And the markers are **retained in the dataset**, flagged, where they serve as
labelled negative controls: *katG* R463L sits 52.3 A from the heme and should not predict
resistance, and it does not.

After attribution: **4,474 solo isoniazid isolates** across 244 *katG* mutations,
**1,513 rifampicin** across 87 *rpoB* mutations, and **2,021 moxifloxacin** across 131
*gyrA* mutations.

### 4.4 Structural features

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

### 4.5 Unit of analysis

Modelling is at the **mutation** level, not the isolate level. Isolate-level modelling is
degenerate here: *katG* S315T alone accounts for 4,091 of 4,474 solo isoniazid isolates,
91% of them, so an isolate-level model would mostly be measuring how often that one variant
appears. Classifying a mutation is also the actual clinical task, since a catalogue grades
mutations.

A mutation's label is resistant if more than half of its solo isolates measured resistant.
For the benchmark a mutation needs at least 3 solo isolates to receive a label, giving
**83 mutations, 48% of them resistance-associated**.

### 4.6 Feature blocks and models

| Block | Features |
|---|---|
| **Sequence** | position along the gene, BLOSUM62 substitution score, change in hydropathy, volume and charge, absolute changes, and log observed frequency |
| **Structure** | distance to drug, log distance, relative solvent accessibility, pocket rank, pocket druggability, membership of a top-3 pocket |

Logistic regression as the interpretable baseline and a random forest (500 trees, minimum
leaf 2, balanced class weights) as the stronger learner. The design document left the
choice of stronger learner open; random forest was selected over gradient boosting because
with 83 training examples the variance reduction from bagging matters more than the bias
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
This is the strong test. The three targets have different resistance mechanisms, so
transfer across them would mean the model learned structural rules rather than one
binding site.

**The deliverable evaluation.** For the reclassification prototype the split is clinical
rather than statistical: train **only** on mutations the catalogue already grades
confidently, then apply to the ones it returns U for. That is exactly the real situation.
The measured phenotypes of the uncertain mutations are never seen in training and are used
only to score the result. The minimum support here is relaxed to 2 solo isolates, since
the uncertain set is rare by construction, giving **62 training mutations and 79 held-out
uncertain mutations, of which 16 are genuinely resistance-causing**.

The deployment model **drops the frequency feature entirely**. At deployment every target
mutation is rare, so a frequency feature would be asked to extrapolate outside its training
range exactly where it matters most. Frequency stays in the methods comparison, where its
job is to prove the structural gain is real, and leaves the prototype, where it would only
cause harm.

## 5. A correctness check before any new claims

Before asking whether the model can grade mutations the catalogue cannot, it is worth
checking the measured labels against the catalogue where the catalogue is confident. If
these disagree badly, nothing downstream is trustworthy.

Of 49 mutations with at least 3 solo isolates that the catalogue grades R or S, the
measured majority phenotype agrees **85.7%** of the time. The disagreements are
asymmetric and in the reassuring direction: of 7 catalogue-S mutations, **zero** measured
resistant, while of 42 catalogue-R mutations, 7 measured susceptible. The catalogue is
conservative. It does not call something susceptible that turns out to be resistant; it
sometimes calls something resistant that is not.

That asymmetry is exactly the behaviour you want from a clinical catalogue, and it also
sets the bar for this project. The danger in the uncertain set is the opposite error, and
it is the one current practice makes by default.

## 6. Results

### 6.1 The uncertainty burden is small in percentage and large in consequence

![**Figure 1.** Left: the share of quality-filtered isolate-drug pairs the CRyPTIC v1.31 catalogue returns U for. Right: among the uncertain pairs covered by a solo-attributable mutation in the modelled gene, the measured resistance rate, with the number of covered pairs inside each bar. A low uncertainty rate is not the same as a low-risk uncertainty rate.](figures/fig2_catalogue_uncertainty.png)

Across 29,314 quality-filtered isolate-drug pairs the catalogue returns U for **1,553,
5.3%**. Per drug: isoniazid 527 (4.8%), rifampicin 293 (2.8%), moxifloxacin 733 (9.0%).

Five percent sounds manageable. The number that matters is what those pairs actually were:
**23.0% of them measured resistant.** Every one of those is a patient whose isolate the
catalogue could not grade and whom current practice would have treated as susceptible.

The per-drug breakdown is where the clinical picture separates. Among the uncertain pairs
this project can reach, **44.1% of isoniazid pairs measured resistant**, against 14.0% for
moxifloxacin and **3.6% for rifampicin**. These three numbers describe three different
clinical situations under one label. Isoniazid uncertainty is close to a coin flip, which
is the worst possible thing for a default-to-susceptible policy. Rifampicin uncertainty is
nearly always genuinely benign.

That spread is itself a finding about **catalogue maturity**. Rifampicin resistance is
dominated by a short, well-characterised stretch of *rpoB*, so by the time a rifampicin
mutation is uncertain it is usually uncertain because it does nothing. Isoniazid resistance
is distributed across a large enzyme with many ways to break it, so its long tail is still
full of real resistance determinants waiting to be catalogued.

**Coverage, stated plainly.** Only **757 of the 1,553 uncertain pairs (48.7%)** carry a
solo-attributable mutation in the gene whose structure is modelled here. The remainder sit
in *inhA*, *ahpC*, *rpoC* and elsewhere. Roughly half of the clinical problem is outside
this prototype's reach, and Section 8 returns to it.

### 6.2 Structural features land where biology says they should

A sanity check before any modelling. The structural pipeline knows nothing about which
residues matter; it measures every residue the same way. If it is working, the famous
resistance positions should stand out on their own.

| Residue | Known role | Distance to drug | In a pocket |
|---|---|---|---|
| *katG* S315 | The dominant isoniazid resistance position worldwide | **2.55 A** from heme | pocket #2 |
| *rpoB* S450 | The dominant rifampicin resistance position | **2.64 A** from rifampicin | interface |
| *rpoB* H445 | Second most common rifampicin position | **3.12 A** from rifampicin | interface |
| *gyrA* A90 | Common fluoroquinolone resistance position | **2.69 A** from moxifloxacin | interface |
| *gyrA* D94 | Most common fluoroquinolone resistance position | **5.11 A** from moxifloxacin | interface |
| *katG* R463 | **Lineage marker, not resistance** | **52.28 A** from heme | pocket #17 |

Every known resistance position is within about 5 A of its drug. The negative control sits
52 A away. The pipeline is measuring what it claims to measure.

### 6.3 Structure adds real predictive signal

![**Figure 2.** Random forest AUC by feature block. Left: pooled across all three drugs under five-fold cross-validation grouped by mutation, so no mutation appears in both train and test (83 mutations). Right: leave-one-drug-out, training on two targets and testing on the third. The dashed line is chance.](figures/fig3_model_comparison.png)

Pooled, with grouped cross-validation, random forest AUC by block:

| Feature block | AUC | Average precision |
|---|---|---|
| Sequence only | 0.740 | 0.734 |
| Structure only | 0.840 | 0.815 |
| **Sequence + structure** | **0.855** | **0.847** |

Structure alone beats sequence alone by a wide margin, and the combination is best. Since
sequence here includes observed frequency, this is a structural gain over and above what
frequency explains.

Feature importances make the same point directly. Across all fourteen features, the two
distance features are ranked first and second and together account for **31.8%** of total
importance, while observed frequency accounts for **6.8%**. The structural block carries
49.4% of importance from 6 of 14 features. The model is not re-deriving a frequency prior
and calling it structure.

The leave-one-drug-out results are where the story stops being uniform:

| Held out | Sequence | Structure | Both |
|---|---|---|---|
| Rifampicin / *rpoB* | 0.466 | 0.712 | **0.774** |
| Moxifloxacin / *gyrA* | 0.689 | 0.847 | **0.883** |
| Isoniazid / *katG* | 0.589 | 0.594 | **0.622** |

Structural rules learned on two targets transfer strongly to a third for rifampicin and
moxifloxacin, and barely at all for isoniazid. A weaker version of this report would
average those three numbers, call it 0.76 and move on. The difference between 0.883 and
0.622 is not noise, and explaining it turned out to be the most valuable thing in the
project.

### 6.4 The central finding: distance works for binding targets, not for a prodrug activator

![**Figure 3.** Measured resistance against distance from the mutated residue to the bound drug or cofactor, faceted by target, for every mutation with at least 2 solo-attributable isolates. Marker area scales with support. The dotted line marks 15 A. The relationship is strong for rifampicin, moderate for moxifloxacin, and essentially absent for isoniazid, and the ordering tracks the drug's mechanism of action rather than data quality.](figures/fig1_distance_vs_resistance.png)

| Drug / target | Mechanism | Spearman rho | p | Mutations > 15 A from the drug |
|---|---|---|---|---|
| Rifampicin / *rpoB* | drug binds the protein directly | **-0.75** | 3e-08 | **0% resistant** (n = 11) |
| Moxifloxacin / *gyrA* | drug binds the protein-DNA complex | **-0.51** | 0.003 | 7% resistant (n = 21) |
| Isoniazid / *katG* | enzyme **activates** the prodrug | -0.32 | 0.017 | **53% resistant** (n = 24) |

For rifampicin the relationship is close to deterministic. Of eleven *rpoB* mutations more
than 15 A from the rifampicin molecule, **not one** causes resistance. For moxifloxacin it
is nearly as clean. For isoniazid, being far from the heme tells you essentially nothing:
over half of distant *katG* mutations cause resistance anyway.

The explanation is mechanistic, and once seen it is obvious. **Isoniazid is a prodrug.**
KatG does not bind isoniazid as an inhibitor; it is the catalase-peroxidase that oxidises
isoniazid into the species that actually kills the cell. Break KatG anywhere, by any
means, and the drug is never switched on. A mutation that destabilises the fold, disrupts
the heme pocket, or truncates the protein from 500 residues away produces resistance just
as effectively as one in the active site. There is no binding interface for a distance to
be measured from, because the drug is a substrate rather than a ligand.

For rifampicin and moxifloxacin the drug is physically present at a site, and resistance
means disrupting that site, so proximity is close to the whole story.

This reframes the weak isoniazid transfer in Section 6.3. It is not a data-quality
failure, and more isoniazid data would not fix it. It is the correct behaviour of a
distance-based feature applied to a target where distance is not the operative variable.
And it generalises into a rule that can be applied **before** running the method:

> Structure-based resistance triage should be expected to work for targets the drug binds
> directly, and should not be expected to work for enzymes that activate a prodrug. The
> drug's mechanism of action tells you which case you are in, in advance, without needing
> any data.

That rule is worth more than a uniform result would have been. A method that works on
average for unexplained reasons is a benchmark. A method with a stated domain of
applicability and a mechanistic reason for its boundary is something a laboratory can
actually decide whether to adopt.

### 6.5 The deliverable: triaging the mutations the catalogue cannot call

![**Figure 4.** ROC on the 79 held-out catalogue-uncertain mutations, 16 of which are genuinely resistance-causing. The model was trained only on catalogue-confident mutations and never saw these phenotypes. Current practice, treating every uncertain call as susceptible, sits at the origin and catches none of the 16.](figures/fig4_uncertain_roc.png)

Trained on 62 catalogue-confident mutations and applied to 79 the catalogue returns U for:

| Model | AUC on the uncertain set | Average precision |
|---|---|---|
| Sequence only | 0.698 | 0.347 |
| **Sequence + structure** | **0.772** | **0.461** |

The structural gain survives the realistic split. Against a baseline that catches nothing
by construction, the comparison at a working threshold:

| Threshold | Flagged | Caught (of 16) | Missed | False alarms | Precision |
|---|---|---|---|---|---|
| 0.30 | 48 | 14 | 2 | 34 | 0.29 |
| 0.40 | 41 | 13 | 3 | 28 | 0.32 |
| **0.50** | **38** | **13** | **3** | **25** | **0.34** |
| 0.60 | 29 | 11 | 5 | 18 | 0.38 |
| 0.70 | 21 | 9 | 7 | 12 | 0.43 |
| Current practice | 0 | **0** | **16** | 0 | n/a |

At a 0.5 threshold the prototype flags 38 of 79 uncertain mutations and catches **13 of
the 16** that genuinely cause resistance. Current practice catches zero.

The per-drug breakdown follows the mechanism finding and the maturity finding exactly.
Isoniazid contributes 12 of the 16 true positives and the model catches 10 of them.
Moxifloxacin contributes 4 and the model catches 3. Rifampicin contributes **none**: all
12 of its uncertain mutations are genuinely susceptible, which is consistent with a mature
catalogue whose remaining uncertainty is benign, and which means the prototype cannot be
meaningfully evaluated on rifampicin at all.

Each prediction carries a readable reason. Two examples from the top of the table:

| Mutation | p(resistant) | Measured | Reason given |
|---|---|---|---|
| *katG* W91R | 0.99 | 1.00 | 6.8 A from heme; buried; pocket #2; non-conservative substitution |
| *gyrA* D94H | 0.88 | 0.73 | 5.1 A from moxifloxacin; partly exposed; non-conservative substitution |

*gyrA* D94H is the clearest success. Position 94 is the most common fluoroquinolone
resistance position in the world, but this particular substitution to histidine was below
the catalogue's confidence threshold. Thirty solo isolates carry it and 73% measured
resistant. The model assigns it 0.88 on structural grounds alone: 5.1 A from the drug, a
non-conservative substitution at a known interface.

### 6.6 Where it fails, volunteered

**The worst false positive is *katG* G234R**, predicted 0.98 and measured 0% resistant
across 3 solo isolates. It is 7.3 A from the heme, buried, and glycine to arginine is
about as non-conservative as substitutions get: the smallest residue replaced by a large
charged one, in a buried position. Every structural signal says this should break the
protein. It does not. Either the fold tolerates it in a way a static structure cannot
show, or 3 isolates is too thin a measurement to trust. Both are plausible and the data
cannot separate them.

**The three missed resistance mutations** are *katG* G279D, *katG* R145P and *gyrA*
A288D. All three have exactly 2 solo isolates, and all three sit far from the drug, at
10.0 A, 11.0 A and 25.4 A. Two are in *katG*, which is precisely where Section 6.4 says
distance should fail. The model's failures are concentrated where the mechanism analysis
predicts they will be, which is at least a coherent failure mode rather than a random one.

## 7. What this means in practice

**The output is triage, not a verdict.** At a 0.5 threshold, precision is 0.34: roughly
two false alarms for every true one. That is poor as a diagnostic and perfectly reasonable
as a **prioritisation tool for confirmatory phenotypic testing**. The realistic deployment
is a laboratory holding hundreds of uncertain isolates and a limited budget for culture-
based drug susceptibility testing. Ranking that queue so the mutations most likely to
matter are tested first is a real operational gain, and the cost of a false alarm in that
setting is one extra culture rather than one wrong prescription.

Framed that way the asymmetry is correct. Missing a resistance mutation means a patient on
a failing drug. A false alarm means a plate.

**It is a catalogue accelerant, not a catalogue replacement.** The gap this fills is
temporal. A mutation is uncertain because the world has not yet accumulated enough
observations of it, and eventually it will. Structural prediction offers a principled
guess in the interim, and more usefully, it tells you which observations to go and get.

**It carries its own domain of applicability.** The mechanism finding means the method
should be deployed on direct drug-binding targets, *rpoB*, *gyrA*, and by extension
*embB*, *pncA* and *rrs*, and should not be relied on for prodrug activators such as
*katG* and *ethA*. This is knowable before any data is collected. In practice, isoniazid
is where the uncertain calls are most dangerous (44.1% resistant) and also where this
method is weakest, which is an uncomfortable but important thing to state rather than
average away.

## 8. Limitations

Stated in order of how much they constrain the conclusions.

1. **Coverage is 48.7%.** Only 757 of 1,553 uncertain pairs involve a mutation in a
   modelled gene. The rest are in *inhA*, *ahpC* and *rpoC*, and the *inhA* promoter in
   particular is a major isoniazid resistance route that this project does not touch
   because it is a promoter rather than a coding change, so there is no residue to measure.
   About half the clinical problem is untouched.

2. **Precision is low**, 0.34 at the working threshold, which is why the framing throughout
   is triage. A clinically deployable version would need either better features or a
   higher-confidence operating point with correspondingly lower recall.

3. **Rifampicin cannot be evaluated.** Its uncertain set contains zero true positives, so
   for one of three drugs the deliverable's central claim is untestable. The RIF result
   in this report is really a statement about catalogue maturity, not about the model.

4. **Support is thin.** The reclassification set requires only 2 solo isolates per
   mutation, so individual measured fractions are noisy, and all three missed positives
   and the worst false positive sit at that minimum. A 2-isolate "measured 100% resistant"
   is two observations.

5. **One static structure per target.** No conformational ensemble, no molecular dynamics,
   no free-energy calculation. Resistance mutations that act through dynamics or stability
   rather than geometry are invisible to these features, which is very likely part of why
   *katG* resists prediction. These were explicit non-goals given five days.

6. **Three drugs, one organism.** The mechanistic rule in Section 6.4 is derived from a
   two-against-one comparison. It is coherent and it is supported, but it rests on one
   prodrug example.

7. **The 83-mutation benchmark is small.** Grouped cross-validation on 83 examples gives
   AUC estimates with wide confidence intervals. The leave-one-drug-out results are the
   more trustworthy half of Section 6.3 precisely because they are harder.

## 9. What I would do next

**Add the missing genes.** *inhA*, *ahpC* and *rpoC* would raise coverage from 48.7%
toward the full uncertain set. *inhA* has structures with its inhibitor bound and would
test the mechanism rule from the other side: it is a direct binding target for the
*activated* form of isoniazid, so distance should work there even though it fails for
*katG*. That is a clean, falsifiable prediction this report makes.

**Replace distance with stability.** The *katG* failure points directly at the fix. A
predicted change in folding free energy, from FoldX or a learned predictor, would capture
loss-of-function anywhere in the protein, which is exactly the mechanism distance cannot
see. I would expect this to help *katG* substantially and the binding targets marginally,
and that asymmetry would be a strong confirmation of the mechanistic account.

**Test the rule on a fourth drug.** Ethionamide is activated by EthA, another prodrug
activator. The rule predicts distance-based features should fail there too. One more
prodrug would turn a two-against-one comparison into something closer to evidence.

**Calibrate properly.** The probabilities are used as a ranking, and reported as a
ranking, but a deployed triage tool should have calibrated probabilities so that a
laboratory can set a threshold against its own testing budget.

## 10. Conclusion

An established tuberculosis resistance catalogue declines to call 5.3% of isolate-drug
pairs, and 23.0% of those pairs are genuinely resistant, including 44.1% of the isoniazid
pairs this project can reach. Current practice treats all of them as susceptible.

Protein structure carries real information about those cases. On mutations the catalogue
grades confidently, adding structural features raises random forest AUC from 0.740 to
0.855 under cross-validation grouped by mutation, with distance to the drug the single
most important feature and observed frequency well behind it. On the clinically honest
split, training only on catalogue-confident mutations and applying to the uncertain ones,
structure raises AUC from 0.698 to 0.772 and the prototype catches 13 of the 16 genuinely
resistance-causing mutations that current practice catches none of.

The information is not uniformly available, and the pattern in its availability is the
result worth carrying away. Distance to the drug predicts resistance almost
deterministically for rifampicin, whose drug binds *rpoB* directly, strongly for
moxifloxacin, and not at all for isoniazid, because KatG activates a prodrug rather than
binding one and can be disabled from anywhere in the protein. The method therefore comes
with a stated boundary and a mechanistic reason for it, and the drug's mechanism of action
tells you which side of that boundary you are on before you start.

For the targets on the right side of it, structure can grade mutations that frequency
cannot, which is precisely the long tail where catalogues fail and where patients are
currently being treated on a default rather than on evidence.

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

World Health Organization. Catalogue of mutations in *Mycobacterium tuberculosis* complex
and their association with drug resistance, second edition. Geneva, 2023.

## Appendix: the top of the reclassification table

The 18 highest-ranked of the 79 catalogue-uncertain mutations, as the prototype emits them.
"Measured" is the fraction of that mutation's solo-attributable isolates that tested
resistant, and was never seen during training. "Correct" marks a prediction above the 0.5
threshold that the measurement confirms. The full 79-row table is
`results/reclassification_table.csv`.

| Drug | Mutation | Solo isolates | p(resistant) | Measured | Correct | Structural reason given |
|---|---|---|---|---|---|---|
| INH | *katG* W91R | 2 | 0.99 | 1.00 | **yes** | 6.8 A from heme; buried; pocket #2; non-conservative substitution |
| INH | *katG* G234R | 3 | 0.98 | 0.00 | no | 7.3 A from heme; buried; non-conservative substitution |
| INH | *katG* Y98C | 2 | 0.97 | 1.00 | **yes** | 6.8 A from heme; buried; pocket #2; non-conservative substitution |
| INH | *katG* Y413H | 4 | 0.96 | 0.25 | no | 9.4 A from heme; buried; pocket #3 |
| MXF | *gyrA* S536R | 2 | 0.94 | 0.00 | no | non-conservative substitution |
| INH | *katG* I266T | 2 | 0.93 | 0.00 | no | 3.7 A from heme; buried; pocket #2; non-conservative substitution |
| RIF | *rpoB* S493W | 2 | 0.93 | 0.00 | no | 8.3 A from rifampicin; buried; non-conservative substitution |
| INH | *katG* D189G | 2 | 0.92 | 1.00 | **yes** | 20.3 A from heme; buried; pocket #20; non-conservative substitution |
| INH | *katG* H97L | 2 | 0.90 | 0.00 | no | 6.7 A from heme; buried; pocket #2; non-conservative substitution |
| INH | *katG* P232A | 3 | 0.89 | 1.00 | **yes** | 3.8 A from heme; buried; pocket #2; non-conservative substitution |
| MXF | *gyrA* D94H | 30 | 0.88 | 0.73 | **yes** | 5.1 A from moxifloxacin; partly exposed; non-conservative substitution |
| INH | *katG* P232S | 2 | 0.86 | 1.00 | **yes** | 3.8 A from heme; buried; pocket #2; non-conservative substitution |
| MXF | *gyrA* G88C | 22 | 0.82 | 0.91 | **yes** | 4.2 A from moxifloxacin; buried; non-conservative substitution |
| MXF | *gyrA* D639G | 2 | 0.81 | 0.50 | no | non-conservative substitution |
| MXF | *gyrA* S698L | 4 | 0.80 | 0.25 | no | non-conservative substitution |
| INH | *katG* N138H | 2 | 0.79 | 1.00 | **yes** | 8.4 A from heme; buried |
| INH | *katG* L298S | 2 | 0.78 | 0.50 | no | 14.9 A from heme; buried; pocket #13; non-conservative substitution |
| INH | *katG* A106V | 2 | 0.77 | 1.00 | **yes** | 6.4 A from heme; buried |

Two things are worth reading off this table directly.

The successes cluster in *katG* positions 91 to 232, a stretch lining the heme pocket.
This is the part of Section 6.4 that cuts the other way: a prodrug activator cannot be
predicted structurally *as a whole*, but the residues that form its active site still can
be. The mechanism finding is a statement about the gene-wide average, not a blanket
prohibition.

The clearest avoidable failure is imputation. Fifteen of the 79 uncertain mutations have
**no structural data at all**, all of them in *gyrA* at positions beyond the region
resolved in 5BS8. The model fills their structural features with the training median,
which hands them plausible-looking values they have not earned, and *gyrA* S536R, D639G
and S698L ride that into the top 15 despite measuring 0.00, 0.50 and 0.25. The
correction is available and was not made in time: **not one of those fifteen mutations is
resistance-causing**, so absent structural coverage is itself a weak negative signal.
Treating missing structure as missing rather than as median would remove three of the
false alarms in the table above at no cost to recall. This is the first thing I would
change.
