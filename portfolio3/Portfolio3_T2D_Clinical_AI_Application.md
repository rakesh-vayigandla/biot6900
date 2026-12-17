# Multimodal Risk Stratification for a Biomarker-Enriched Cardiovascular Trial in Type 2 Diabetes

## Turning a five-gene target package into an enrollment decision, and auditing what would have to be true to trust it

Rakesh Vayigandla · BIOT 6900 · Portfolio Deliverable 3 · Part III Synthesis · December 2026

---

## 1. The clinical question, and an honest map of what supports it

**The decision.** A trialist is designing a cardiovascular outcomes trial of an anti-inflammatory or lipid-directed agent in type 2 diabetes and must choose who to randomize. The question this application answers is **patient stratification for enrollment**: given a patient's clinical record and a genomic signature, should they be entered into the trial?

**The cohort and the outcome.** High-risk T2D adults, 900 patients followed for 48 months, with **165 events, an 18.3% event rate**. The outcome is **time to first 3-point MACE**: cardiovascular death, non-fatal myocardial infarction, or non-fatal stroke. The answer serves a trialist at the design stage rather than a clinician at the bedside, and that distinction sets the standard of proof: a wrong enrollment decision wastes a screening slot, while a wrong prescribing decision harms a patient.

**Why a good answer changes what happens.** An all-comers design on this population requires 702 events and **4,506 patients**. Enriching to the top 40% of the signature requires 248 randomized. The registry says this matters: of 36 terminated T2D trials recording a reason, **9 (25%) cite accrual or recruitment**, not efficacy. A quarter of the failures in this disease are enrollment failures, so enrollment is a modelling problem worth solving.

**What supports this application, and what does not.** Part III gave me four labs, and I had a free choice of cohort in two of them. In both I stayed on the T2D thread I have carried since Part I: Lab 9 is diabetic ketoacidosis, a diabetes decompensation, and Lab 12 is T2D outright. The other two cohorts were specified by the assignment and are not diabetes. Rather than force them into the story, I state the position in one table and then use each lab for the job it can actually do.

| Layer | Lab | Cohort it ran on | Status here |
|:--|:--|:--|:--|
| Clinical / EHR, NLP | 9 | DKA admissions, synthetic, n = 400 | on thread: a diabetes population |
| Imaging | 10 | PathMNIST colorectal tiles | **off thread**: contributes a transferable trust result, not data |
| Multimodal fusion | 11 | TCGA-BRCA, synthetic stand-in, n = 950 | **off thread**: contributes an architectural result, not a T2D measurement |
| Stratification and trial design | 12 | T2D, constructed, n = 900 | on thread: the application itself |
| Target nomination, PRS | Parts I and II | T2D | on thread: supplies the signature and its failure mode |

Figure 1 is the application that results. Two of the three modality blocks are populated for T2D; the imaging block is drawn open because this cohort has none.

![**Figure 1.** The multimodal application. Clinical and genomic blocks are standardized and concatenated before a single model (early fusion), producing a continuous risk score that is both prognostic and predictive of treatment benefit, which is then thresholded into an enrollment decision. Each block is annotated with the lab that supplies its evidence. The imaging block is drawn with a dashed border because no imaging was acquired in this cohort; Lab 10 supplies the standard such a block would have to meet, not data for it.](figures/fig1_integration_schematic.png)

## 2. The clinical and EHR layer: what NLP adds, and the rule it imposes on every later feature

**Lab 9 cohort.** 400 synthetic DKA admissions, three notes each (admission, day 2, discharge), **23% in-hospital mortality**. Concepts were extracted with a ConText-style assertion engine returning present, absent, historical, family or hypothetical, over a configured vocabulary of three early signals (severe acidosis, altered mental status, precipitating infection) and three interventions.

**What the NLP layer adds over keyword matching.** For `severe_acidosis`, naive keyword counting finds **206 patients** and assertion-aware extraction finds **132**. Thirty-six percent of mentions were negated, historical, familial or hypothetical, and a structured-field query or a plain string match would have carried all of them into the model as positives. That gap is the measurable value of the NLP layer.

**The outcome model, and the result that actually matters.** Five-fold cross-validated AUROC for in-hospital mortality was **0.929** with all features. That number is almost entirely an artefact. Permutation importance ranked `renal_replacement` first at 0.111, more than twice the next feature, followed by `comfort_care` (0.048), `pressors` (0.034) and `intubation` (0.032). Every intervention outranked every physiological finding. Age (0.016) and lactate (0.007) were the first legitimate entries.

| Model | CV AUROC | Discrimination above chance |
|:--|:--:|:--:|
| All features | 0.929 | 0.429 |
| Three declared consequences removed | 0.858 | 0.358 |
| All leakage removed, including `renal_replacement` | **0.739** | **0.239** |

**Forty-four percent of the model's above-chance discrimination was leakage**, and the single feature I had not flagged cost more (0.119) than the three I had planted deliberately (0.071 combined). The diagnostic that separated signal from leakage was not importance but **documentation timing**: my genuine signals appear only in the admission note, while every leaked feature appears only in the final note. A finding written down on arrival cannot have been caused by an outcome that has not happened yet.

**What this layer contributes to the trial application.** It supplies a hard admissibility rule, and the rule is what carries over, not the DKA numbers. **A feature may enter the enrollment model only if it is timestamped before the screening visit.** Applied to Figure 1, that excludes anything documented during or after the index cardiovascular event, which is the T2D analogue of `renal_replacement`: revascularization, heart-failure admission, initiation of guideline-directed therapy after an event. It also tempers expectations for the clinical block. In the leakage-free Lab 9 model, discrimination rested on age (0.147) and lactate (0.086), with **every extracted text concept at 0.015 or below**. Note-derived features survived the audit but carried little weight, which is consistent with the clinical block being the weakest single modality in Lab 11 as well (AUC 0.559).

## 3. The imaging layer: an explicit gap, and the standard it would have to meet

**The gap, stated plainly.** No imaging was acquired in the T2D cohort, so there is no imaging model in this application. In a real cardiovascular outcomes trial the modality would be retinal photography, which is already routine in diabetes screening, or coronary CT calcium scoring. Lab 10 ran on PathMNIST colorectal tissue tiles, which is neither. What it produced is a result about **when an imaging model may be trusted**, and that is what I carry forward.

**The experiment.** Two DenseNet121 models, identical except that one saw a synthetic stain and scanner colour cast applied to every tumour tile in training and validation. The cast strength was chosen against a control first: across a severity ladder the clean model's flip rate never exceeded 6.3%, and I used the subtlest setting that still reads as a different laboratory's stain.

| | clean model | confounded model |
|:--|:--:|:--:|
| validation accuracy | 0.968 | **1.000** |
| accuracy on clean test data | **0.950** | **0.583** |
| tumour recall with cast, then without | 0.953 to 0.943 | 1.000 to **0.167** |
| normal tiles called tumour once cast is added | **5.0%** | **81.7%** |

**The confounded model reported perfect validation accuracy, better than the honest model's, and scored 0.583 on clean data.** On the metric most projects report it was the superior model. Figure 2 asks it why.

![**Figure 2.** The confounded model on a single normal tile, without and with the stain cast. The prediction flips from normal to tumour, but the Grad-CAM maps before and after correlate at only +0.089 and the occlusion maps at -0.014. The heat moves from tissue to other tissue and at no point indicates the cause, because the cause is a property of every pixel at once and a spatial map has no axis on which to express it.](figures/fig2_gradcam_flip.png)

**The transferable result, and why it governs this application.** Grad-CAM **passed** a model operating near chance. Applying the standard interpretability checklist question, "is the heat on plausible morphology?", returns a pass in both conditions. A spatial saliency map answers *where in this image the evidence is*; a global confounder does not live at a where. An entire class of confounders is therefore invisible to the tool reached for first, and nothing in the map warns you.

The T2D analogue is concrete and not hypothetical. Retinal cameras differ by manufacturer, illumination and site, and a trial recruiting from both a tertiary diabetes centre and community practices will have a device signature correlated with disease severity through referral patterns rather than biology. That is the stain cast exactly. The protective measures Lab 10 identified are therefore written into Section 7 as requirements: external validation at an unseen site, performance stratified by device and site with that metadata captured at collection, and perturbation testing as a release gate. **Explainability is evidence, never clearance.**

## 4. Multimodal integration: the fusion choice, and the one claim that transfers

**Cohort, stated first.** Lab 11 specified TCGA-BRCA. The bundled cohort file was not distributed, so the loader fell through to its documented synthetic stand-in, which the notebook prints as its first output. The target was five-year survival, 456 positive of 950 patients. Expression and clinical data cover all 950 and imaging covers 616, so the fusable cohort is **616 patients with 35.2% dropout**; the label rate is 48.0% overall against 48.2% among the dropped, so dropout is not selecting on outcome. Every transform was fitted on training rows alone: `StandardScaler` then PCA on the 431 training patients only, reducing expression from 800 dimensions to 50 components and imaging from 128 to 24, so an 80-dimensional fused vector carries all three blocks at comparable width instead of letting 800 genes drown 4 clinical variables.

![**Figure 3.** Panel A: test AUC for six strategies on 185 held-out patients. Late fusion recovers four thousandths over the best single modality; early fusion gains 0.119 on identical inputs and the same split. Panel B: early-fusion AUC by PAM50 subtype with 2,000-sample bootstrap intervals. The point estimates range over 0.087 and every interval overlaps every other, so the apparent ranking is not resolved. Cohort: TCGA-BRCA synthetic stand-in, not the T2D cohort.](figures/fig3_performance_subgroup.png)

**The fusion choice is early fusion, and the evidence is the gap between the late-fusion and early-fusion bars in Figure 3A.** Late fusion scored 0.716 against the best single modality's 0.712, a gain indistinguishable from noise. Early fusion, on the same inputs and split, reached **0.831, a gain of 0.119**. Taken alone the late-fusion result would have supported the conclusion that these modalities are redundant and fusion is not worth the engineering. The question the scoreboard answers is not whether to fuse but **where**, and the two answers differ by a wide margin.

**Why the gap exists.** Late fusion fits one model per modality and averages their predicted probabilities. Each model sees only its own block, so an average can combine only evidence that each modality already expresses alone. If signal lives in the *relationship between* two modalities, no per-modality model can represent it and no later averaging can reconstruct it: the information is destroyed the moment each block is reduced to a single number. This cohort was built with exactly that structure, a cross-modal product term whose factors carry almost no signal alone.

**What transfers to T2D and what does not, stated explicitly.** The magnitude 0.119 is a property of a simulation whose generating equation I can read, and it does not transfer. The **architectural claim does**, because it is a statement about what averaging probabilities can represent rather than about breast cancer. For the application in Figure 1 the interaction hypothesis is specific and biologically motivated: LPL is a lipase whose effect depends on substrate availability, so a lipid-axis contribution may be prognostic only at particular triglyceride levels, and an inflammatory score may matter only where renal function is preserved. In each case risk is a product rather than a sum, and a late-fusion system cannot express the sentence "this signature matters, but only in that metabolic context". That is why Figure 1 fuses early.

**Missing modalities.** Simulating the entire test set arriving without a slide, late fusion drops from 0.716 to 0.691 by simply holding a vote, while early fusion drops from 0.831 to 0.762 because its fixed-width input must be filled with the training mean. Early fusion degrades almost three times as badly **and I would still deploy it**, because 0.762 beats late fusion both with a slide (0.716) and without one (0.691). The architecture that degrades worse is still ahead after degrading. What is given up is transparency: late fusion's failure is legible because a vote is missing, while early fusion returns a confident-looking probability from a vector that is 30% fabricated, with nothing in the output distinguishing that patient from one with a complete workup. The deployment I would argue for therefore carries a **mandatory modality-availability flag on every result**, and where a modality is missing often rather than occasionally, a **second model trained on the modalities actually present**, selected at prediction time, rather than imputation.

**Subgroups.** Figure 3B gives early-fusion AUC by PAM50 subtype with bootstrap intervals. The spread across subtypes is 0.087, which invites a ranking, and the intervals forbid one: Basal runs 0.662 to 0.921 and LumB 0.773 to 0.978. **I cannot claim this model is worse for Basal patients; I can only report that I am unable to certify it is not.** Her2, at 25 patients and 12 events, has an interval spanning nearly 0.3 of AUC and its apparent strong performance is close to meaningless. The correct response is not to distrust one subgroup but to refuse deployment until each has a validation set large enough to produce an interval worth reading, which means hundreds per group rather than dozens.

## 5. From prediction to a clinical decision

**The signature, and the detail that decides whether it works.** The score is the five-gene multi-omics target set nominated in Part I: **CSF1, TNFRSF11A, CTSZ, IL17RB and LPL**, combined as a weighted standardized score. Four genes enter positively. **LPL enters at -0.40**, because the Part I plasma proteomics found LPL inversely associated with disease (log hazard ratio -0.84), so higher LPL is protective. A signature that gave LPL a positive weight because its transcript is elevated would rank precisely the wrong patients as high risk. This is the single clearest place where a Part I result changes a Part III model, and Figure 4 is the stratification it produces.

![**Figure 4.** Freedom from MACE by signature tertile over 48 months in the constructed T2D cohort. Event rates run 13.3%, 18.7% and 23.0% across low, intermediate and high. The separation is monotone across three groups rather than produced by one arbitrary cut, which is evidence that the score orders risk rather than that a single threshold happened to split the cohort.](figures/fig4_km_by_tertile.png)

**Prognostic, and why that is not sufficient.** The three-group log-rank gives **p = 0.0071**, high versus low gives p = 0.0015, and a Cox model gives **HR 1.367 per standard deviation (95% CI 1.174 to 1.592)**. The signature is prognostic. But a prognostic marker identifies who will do badly, not who will respond, and excluding low-risk patients on a prognostic marker alone merely removes events the trial needs. Enrichment requires the marker to be **predictive**.

**It is predictive, and the subgroup view is the evidence.** A Cox model with a signature-by-treatment interaction gives **interaction HR 0.574 (p = 0.00042)**. Estimated separately inside each tertile, the treatment effect does not merely weaken as the signature falls, it reverses sign.

| Signature tertile | n | Events | Treatment HR | 95% CI | p |
|:--|:--:|:--:|:--:|:--:|:--:|
| Low | 300 | 40 | **1.697** | 0.906 to 3.176 | 0.099 |
| Intermediate | 300 | 56 | 0.804 | 0.476 to 1.358 | 0.414 |
| High | 300 | 69 | **0.483** | 0.292 to 0.796 | 0.0043 |

This is a **qualitative interaction**. In the high tertile the therapy roughly halves the hazard; in the low tertile the point estimate is 1.697, and while its interval crosses 1 and I will not claim harm is established, the direction is unambiguous and the trend across tertiles is orderly. That changes the argument from efficiency to ethics: an all-comers trial would randomize low-signature patients to a therapy from which they appear to derive no benefit, and would then dilute a real effect in the high group with a null or reversed one in the low group.

**The threshold, where the intuitive answer is wrong.** A tighter cut enriches for responders and cuts the events needed, but shrinks the eligible fraction so more patients must be screened per randomization. Those effects oppose, and only one of the two columns below is monotone.

| Cut | Eligible | Event rate | Observed HR | Events needed | Randomized | **Screened** |
|:--|:--:|:--:|:--:|:--:|:--:|:--:|
| none (all-comers) | 100% | 0.183 | 0.809 | 702 | 4,506 | **4,506** |
| top 50% | 50% | 0.209 | 0.477 | 57 | 322 | **644** |
| **top 40%** | 40% | 0.214 | 0.434 | 45 | 248 | **619** |
| top 25% | 25% | 0.271 | 0.441 | 47 | 203 | **813** |
| top 15% | 15% | 0.304 | 0.382 | 34 | 132 | **878** |

The randomized column falls monotonically, so a naive reading says cut as tight as possible. **The screened column bottoms out near the top 40% and then rises again**, because past that point the eligible fraction shrinks faster than the required sample does. Screening cost, not randomization cost, is what a biomarker trial actually pays, so the efficient threshold is nearer the top 40% than the top 15%.

**Power, and the assumption that dominates it.** Required events come from the Schoenfeld formula at two-sided alpha 0.05 and 80% power, with event rate 0.23 and dropout 0.15. I powered on a **target HR of 0.70, not the observed 0.483**. The observed figure is a subgroup estimate from 300 patients and 69 events with an interval running to 0.796, and subgroup effects selected because they are large are biased upward in magnitude; 0.70 sits near the conservative end of that interval and matches what the successful T2D cardiovascular outcome trials actually delivered. This gives **247 required events and 1,262 patients randomized**. Powering on 0.483 would have demanded about 281 patients, a 4.5-fold difference driven entirely by one assumption.

**Feasibility.** From 600 T2D records pulled from the ClinicalTrials.gov v2 API, median planned enrollment is 89 patients and 71 trials are actively recruiting, so this design is roughly four times the size of the median active phase 2/3 T2D study and competes for patients with 71 others. A Poisson-gamma accrual simulation at a deliberately conservative 0.8 randomizations per site per month gives a median of 39.5 months at 40 sites, and reaching 1,262 patients inside a 24-month window at the 95th percentile requires about **80 sites**. Feasible, but a genuine phase 3 programme, with a screening burden of roughly 3,800 patients that has to be funded explicitly.

## 6. Connection back to Parts I and II

**Part I supplies the signature, including its signs.** The five genes were not chosen for this deliverable; they came out of multi-omics integration across GWAS, plasma proteomics in 47,600 UK Biobank participants and expression, then through druggability and structural triage. LPL ranked first on that package (GWAS 0.92, plasma HR 0.56 protective, small-molecule tractability 0.30, with a ligand-confirmed catalytic pocket in 6OB0 at 0.35 Å RMSD), nominating a small-molecule activator or stabilizer. CSF1 ranked second (HR 1.58, risk-increasing, antibody tractability 0.69). The **sign** of LPL's weight in Section 5 is inherited directly from that proteomic hazard ratio, which is the most consequential single number any earlier part of the course contributed to this application.

**Part II supplies the failure mode of the enrollment threshold, and this is the connection that matters most.** Section 5 enrolls patients by taking the top 40% of a score that is partly genomic. Part II measured what happens to exactly that kind of threshold across ancestries, and the result is not reassuring. Discrimination collapsed from **AUC 0.672 in European-ancestry individuals to 0.493 in African-ancestry individuals**, with mean tag-to-causal linkage r-squared of 0.82 against 0.44 explaining the ordering. The distributions also shift, so a single nominal 10% cutoff flagged **28.0% of African-ancestry and 2.2% of East Asian-ancestry individuals**, and the people it flagged did not carry equal risk: observed risk above the cutoff was 0.67 in European-ancestry individuals against 0.39 in African-ancestry individuals, barely above that group's 0.37 base rate. Figure 5 shows both failures.

![**Figure 5.** From Part II. Left: polygenic score distributions by ancestry, displaced by 0.74 SD in the African-ancestry group as a property of allele frequencies rather than of risk. Right: calibration by ancestry, where the African-ancestry curve is nearly flat and reaches only 39% observed risk where 67% is predicted. Discrimination and calibration fail separately, which is why both must be reported for the enrollment score in Section 5.](figures/fig5_prs_ancestry.png)

Two checks make this robust rather than an artefact of the simulated phenotype in that lab. The pattern reproduces on **real published T2D scores**, which flagged 21% of East Asian-ancestry and 18% of South Asian-ancestry individuals against 3% of European-ancestry individuals, with the affected groups differing from the Alzheimer's case, confirming the shift is a property of each score's construction. And two real T2D scores, on the same 2,336 people at the same 287 positions, **correlate at only r = 0.65**.

**The design consequence is concrete.** The top-40% cut in Section 5 is not ancestry-neutral, and applied unchanged it would enroll partly on ancestry rather than on risk, most aggressively for the group least represented in the source GWAS. Three requirements follow into the protocol: define the threshold on **within-ancestry percentiles** rather than a single pooled cut, report **enrollment fraction by ancestry as a monitored quantity** with pre-specified limits, and check **calibration separately from discrimination**, because Part II showed the two fail independently and an AUC alone would have hidden the distributional shift entirely.

**Where the thread genuinely breaks, and I am not going to paper over it.** The fusion analysis in Section 4 is breast cancer and has no connection to my Part I targets or Part II genomics. TCGA-BRCA was specified by the assignment, its expression block is a 50-component PCA of 800 unnamed genes rather than a curated target set, and no amount of framing makes those components into CSF1 or LPL. What that lab contributes here is an architectural result and a subgroup-uncertainty result, both of which are statements about modelling rather than about a disease, and I have used it only for those. Likewise Lab 10's colorectal tiles share no biology with diabetic retinopathy; its contribution is a demonstration about saliency maps that would hold on any imaging modality.

## 7. Limitations, validation, and what deployment would require

**Every cohort here is synthetic or constructed, and none of this is a clinical finding.** The Lab 9 DKA cohort and its notes are generated. The Lab 11 cohort is the notebook's documented synthetic stand-in, and I can read its generating equation, which is why the 0.119 fusion gain is not transferable. The Lab 12 T2D cohort is one I built with a hazard model in which the signature is both prognostic and predictive, so recovering those properties is not independent evidence that this signature predicts response in real patients. Lab 10 used real PathMNIST images with a synthetic confounder applied deterministically to 100% of one class, so real-world reliance would be weaker and harder to detect. **What this document establishes is that the design logic and the pipeline are correct**: that a qualitative interaction is what justifies enrichment, that screening burden is not monotone in threshold tightness, that fusion depth decides whether fusion helps, and that standard explainability tooling can clear a worthless model. The biological claim, that a CSF1/TNFRSF11A/CTSZ/IL17RB/LPL score predicts response to an anti-inflammatory or lipid-directed agent in T2D, is a hypothesis this work motivates and does not test.

**Validation not yet done, in priority order.** *External validation at a site contributing no training data* is the highest-value test, because it is the only one that breaks a site-to-label correlation; Lab 10's clean-data score of 0.583 is precisely what a site change would have exposed and nothing internal came close to revealing it. *Locking the threshold on an independent dataset*: the top-40% cut and the 0.483 subgroup HR were both estimated on the cohort that produced them, so both are optimistically biased and a confirmatory trial cannot inherit either. *Per-subgroup validation sets in the hundreds*, since Lab 11's intervals span up to 0.3 of AUC at n = 25. *Prospective calibration by ancestry*, for the reasons in Section 6.

**Calibration and subgroup performance are separate obligations.** Part II is the direct evidence: one ancestry group had acceptable discrimination with good average calibration while another had a wholly displaced distribution that AUC could not see, and a calibration-in-the-large check alone would have missed the collapse in ranking. Reporting one and not the other would hide a real failure in either direction.

**Explainability as it bears on trust.** Section 3 is a warning rather than a reassurance. Any release protocol that treats "the heatmap looks sensible" as a sign-off criterion will certify a model performing at chance. Interpretability belongs in the evidence file, never in the clearance decision, and it must be paired with a control model or control condition, because a suspicious number has no interpretation without a comparison.

**Robustness and deployment concerns a reviewer would raise.** Missing modalities need a declared policy, and mine is an availability flag on every result plus a separately trained reduced model where a modality is routinely absent, not silent mean imputation. Proportional hazards underlies every hazard ratio quoted here, so I tested rather than asserted it: scaled Schoenfeld residuals give p = 0.939 for the signature, 0.654 for treatment, 0.775 for prior cardiovascular disease and 0.084 for age, with nothing crossing 0.05 and age the one worth watching over longer follow-up. Distribution drift needs to be a first-class alarm rather than a quarterly review, because Lab 10 showed the failure mode is a jump toward chance rather than a gentle degradation, and it would be invisible to anyone monitoring only the model's confidence scores. Finally, the whole design is most exposed, in order, to **the effect size it assumes** (0.483 versus 0.70 moves the trial from 281 to 1,262 patients), the event rate it achieves, and the accrual rate it sustains.

**The standard this has to meet.** This model does not prescribe, which lowers the bar relative to a diagnostic: its error costs a screening slot and a diluted trial rather than a patient's treatment. But a trial enrolled on a miscalibrated genomic threshold produces an answer about the wrong population, and that error is not discovered for four years and 1,262 patients. The honest summary is that the pipeline is sound, the design logic is defensible, and not one number in it has yet been measured on a real patient.

---

### AI tool use

The analysis, modelling decisions, cohort constructions and clinical interpretation here are mine, as is the argument. I used Claude (Anthropic) to assemble the prose from my committed Part III lab reports and notebooks, to re-plot Figures 1 and 3 from values already in those reports, and for copy-editing. Figures 2, 4 and 5 are the lab figures as originally generated.

### Underlying work

Repository: **https://github.com/rakesh-vayigandla/biot6900**

`module9/` (clinical NLP and leakage audit), `module10/` (imaging confounder and Grad-CAM), `module11/` (fusion and subgroups), `module12/` (survival, enrichment, feasibility), `portfolio1/` and `portfolio2/` (Part I targets, Part II polygenic risk). No new model was trained for this deliverable.
