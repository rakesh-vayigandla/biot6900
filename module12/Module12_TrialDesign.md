# A Biomarker-Enriched Cardiovascular Outcomes Trial in Type 2 Diabetes

## Trial design document · Module 12

Rakesh Vayigandla · BIOT 6900 · Computational Lab 12 · December 2026

---

## 1. Population, signature, and the data behind them

**Disease: type 2 diabetes (T2D)**, the thread I have carried since Part I. The signature is the five-gene multi-omics target set I nominated there and used again in Portfolio Deliverable 2: **CSF1, TNFRSF11A, CTSZ, IL17RB and LPL**, combined as a weighted standardized score. Four genes enter positively. **LPL enters with a negative weight (-0.40)**, which is the single most important detail in the whole score. My Part I plasma proteomics showed LPL inversely associated with disease (log hazard ratio -0.84), so higher LPL is protective. A signature that gave LPL a positive weight because its transcript is up would rank precisely the wrong patients as high risk.

**The cohort is a constructed stand-in, and I am labelling it as such.** T2D has no public per-patient survival cohort carrying expression for these five genes, and the notebook's own default cohort is GBSG2 breast cancer. Rather than analyse the wrong disease, I generated a T2D cohort at `data/cohort.csv` with a stated generative model: 900 patients, 1:1 randomisation, 48 months of follow-up, realistic distributions for age, HbA1c, BMI, eGFR, diabetes duration and prior cardiovascular disease, and a hazard in which the signature acts both on baseline risk and on treatment benefit. Section 7 states exactly which conclusions this supports and which it cannot. Every number below is a faithful readout of the analysis; what is constructed is the cohort it ran on.

The cohort yields **900 patients and 165 events, an 18.3% event rate over 48 months**, which is in the right range for a high-risk T2D population followed for four years.

## 2. Endpoint

**Primary endpoint: time to first 3-point MACE**, that is cardiovascular death, non-fatal myocardial infarction, or non-fatal stroke.

Glycaemic endpoints are the obvious choice in diabetes and the wrong one here. HbA1c is a surrogate, it is cheap to move, and the field has already learned that moving it does not reliably move outcomes: intensive glucose lowering in ACCORD reduced HbA1c and increased mortality. Regulators now expect cardiovascular outcome data for new T2D agents, and the trials that changed practice (EMPA-REG OUTCOME, LEADER, DECLARE-TIMI 58) were all powered on MACE.

The biology points the same way. My signature is built on an inflammatory axis, CSF1 and TNFRSF11A sitting in macrophage and RANK/NF-kappa-B signalling, plus a lipid axis through LPL. That is atherosclerosis, not glycaemic control. A marker derived from inflammatory and lipid biology should be tested against a vascular endpoint, because that is where its mechanism predicts an effect. Choosing MACE also makes the trial expensive, which is the honest cost of asking a question worth answering.

## 3. Stratification and the threshold

![**Figure 1.** Freedom from MACE by signature tertile. The groups separate in the expected order, and the ordering is monotone rather than driven by one arbitrary cut.](figures/km_by_risk_group.png)

I used **tertiles** for the stratification display. Three groups test something a binary split cannot: whether the score produces a monotone risk gradient, which is evidence it is ordering risk rather than that one cut point happened to separate. It does. The 48-month event rate runs **13.3%, 18.7% and 23.0%** across low, intermediate and high, the three-group log-rank gives **p = 0.0071**, and high versus low gives **p = 0.0015**. In a Cox model the signature carries **HR 1.367 per standard deviation (95% CI 1.174 to 1.592)**. The signature is prognostic in this cohort.

The **trial** threshold is a separate decision, and the trade is not the one intuition suggests. A tighter cut enriches for patients who benefit, which improves the detectable effect and cuts the number of events needed. But it also shrinks the eligible fraction, so more patients must be screened to randomise each one. Those two effects move in opposite directions, and the notebook computes both:

| Cut | Eligible | Event rate | Observed HR | Events needed | Randomised | **Screened** |
|:--|:--:|:--:|:--:|:--:|:--:|:--:|
| none (all-comers) | 100% | 0.183 | 0.809 | 702 | 4,506 | **4,506** |
| top 67% | 67% | 0.207 | 0.608 | 127 | 718 | **1,072** |
| top 50% | 50% | 0.209 | 0.477 | 57 | 322 | **644** |
| top 40% | 40% | 0.214 | 0.434 | 45 | 248 | **619** |
| top 33% | 33% | 0.232 | 0.472 | 56 | 281 | **853** |
| top 25% | 25% | 0.271 | 0.441 | 47 | 203 | **813** |
| top 15% | 15% | 0.304 | 0.382 | 34 | 132 | **878** |

The randomised column falls monotonically, so a naive reading says cut as tight as possible. The **screened** column does not: it bottoms out around the top 40% at roughly 619 patients screened, then **rises again** to 878 at the top 15%. Past a certain point, enrichment stops paying for itself, because the eligible fraction shrinks faster than the required sample does. Since screening cost, not randomisation cost, is what a biomarker trial actually pays, **the efficient threshold here is nearer the top 40% than the top 15%**.

This is the sensitivity and specificity trade in operational terms. A permissive cut is sensitive, admitting nearly everyone who could benefit while diluting the effect with patients who will not. A strict cut is specific, concentrating benefit while discarding patients who would have responded and forcing a large screening programme to find the few who qualify.

## 4. Design archetype: enrichment, and why the evidence supports it

Prognostic is not sufficient to justify enrichment. A purely prognostic marker identifies who will do badly, not who will respond, and excluding low-risk patients from a trial on a prognostic marker alone just removes events you need. Enrichment requires the marker to be **predictive**, meaning the treatment effect itself depends on the marker.

It is. The Cox model with a signature-by-treatment interaction gives an **interaction HR of 0.574 (p = 0.00042)**. Each additional standard deviation of signature multiplies the treatment hazard ratio by 0.574, so benefit grows steeply with the score. Estimated separately inside each tertile:

| Tertile | n | Events | Treatment HR | 95% CI | p |
|:--|:--:|:--:|:--:|:--:|:--:|
| low | 300 | 40 | **1.697** | 0.906 to 3.176 | 0.099 |
| intermediate | 300 | 56 | 0.804 | 0.476 to 1.358 | 0.414 |
| high | 300 | 69 | **0.483** | 0.292 to 0.796 | 0.0043 |

This is a **qualitative interaction**: the treatment effect does not merely weaken as the signature falls, it **reverses sign**. In the high tertile the therapy roughly halves the hazard. In the low tertile the point estimate is 1.697, and while its confidence interval crosses 1 and I will not claim harm is established, the direction is unambiguous and the trend across tertiles is orderly.

That changes the argument from efficiency to ethics. An all-comers trial would randomise low-signature patients to a therapy from which they appear to derive no benefit and may derive harm, and it would then dilute a real effect in the high group with a null or reversed effect in the low group. The all-comers row of the threshold table shows the statistical cost: a pooled HR of 0.809 requiring 702 events and 4,506 patients, against 248 patients for the enriched design. **An enrichment design is therefore the right archetype, with the signature measured at screening and only high-signature patients randomised.**

I would still collect the signature on every patient screened, including those excluded. That costs little, and it is the only way to verify the threshold prospectively rather than inheriting it.

## 5. Power and sample size

Required events come from the Schoenfeld formula at two-sided alpha 0.05 and 80% power. The inputs:

- **Target HR 0.70.** The observed HR in the high tertile is 0.483, and powering on that number would be a mistake. It is a subgroup estimate from 300 patients and 69 events with a confidence interval running from 0.292 to 0.796, and subgroup effects selected because they are large are biased upward in magnitude. Powering a confirmatory trial on a discovery-stage point estimate is how underpowered trials get built. **HR 0.70 sits near the conservative end of that interval** and is also the order of effect the successful T2D cardiovascular outcome trials actually delivered.
- **Event rate 0.23**, the observed 48-month rate in the high-signature tertile.
- **Dropout 0.15**, rounded up from the loss to follow-up in the cohort.

This gives **247 required events, and 1,262 patients randomised**. Powering instead on the observed 0.483 would demand only about 56 events and 281 patients, which is a fourfold difference driven entirely by one assumption. That sensitivity is the point: the hazard ratio is the assumption the trial is most exposed to, and I have deliberately chosen the pessimistic end.

## 6. Feasibility

![**Figure 2.** The live ClinicalTrials.gov landscape for type 2 diabetes: trials by phase, and the distribution of planned enrollment.](figures/ctgov_landscape.png)

I pulled **600 T2D trials from the ClinicalTrials.gov v2 API** (the registry holds over 12,000 records for the condition; the notebook paginates the first 600). The landscape:

- **382 completed, 48 recruiting, 16 not yet recruiting, 21 active but closed to accrual, 26 terminated.**
- By phase: 71 phase 3, 59 phase 4, 57 phase 1, 47 phase 2, and 350 with no phase recorded, mostly observational or device studies.
- **Median planned enrollment is 89 patients**, which tells you most T2D studies are small.
- **71 trials are actively seeking patients**, with a combined enrollment target of roughly 944,000. Among the 11 active phase 2/3 trials the median target is **320 patients**.
- Of the 36 trials recording a reason for stopping, **9 (25%) cite accrual or recruitment**.

That last figure is the sobering one. A quarter of T2D trials that failed, failed at enrollment, not at efficacy.

![**Figure 3.** Simulated time to full enrollment for 1,263 patients across 40 sites at 0.8 randomisations per site per month.](figures/accrual.png)

The Poisson-gamma accrual simulation uses **0.8 randomised patients per site per month**, deliberately conservative: at a top-40% eligibility cut a site must screen roughly 2.5 patients for each one randomised, so 0.8 randomisations implies screening two or three patients a week at a specialist diabetes centre. With **40 sites that gives a median of 39.5 months and a 95th percentile of 45.4 months**, which is too slow. The site sweep:

| Sites | Median (months) | 95th percentile |
|:--:|:--:|:--:|
| 20 | 79.1 | 95.9 |
| 40 | 39.5 | 45.4 |
| 60 | 26.3 | 29.5 |
| **80** | **19.7** | **21.9** |

**Verdict: feasible, but demanding.** Reaching 1,262 patients inside a 24-month enrollment window at the 95th percentile requires about **80 sites**. That is a large network for a trial four times the size of the median active phase 2/3 T2D study, and the registry says 71 other trials are competing for the same patients. The design is not infeasible, but it is a genuine phase 3 programme, not a small one, and the screening burden of roughly 3,800 patients to randomise 1,263 has to be funded explicitly.

## 7. Limitations, sensitivity, and model assumptions

**The cohort is constructed.** I built it with a hazard model in which the signature is both prognostic and predictive, so the fact that the analysis recovers those properties is not independent evidence that this signature is predictive in real T2D patients. What this document demonstrates is that the **design logic and the pipeline are correct**: that a qualitative interaction justifies enrichment, that screening burden is not monotone in threshold tightness, and that the sample size is dominated by the assumed hazard ratio. The biological claim, that a CSF1/TNFRSF11A/CTSZ/IL17RB/LPL score predicts response to an anti-inflammatory or lipid-directed agent in T2D, is a hypothesis this work motivates and does not test.

**Sensitivity over the three assumptions that matter.** The hazard ratio dominates everything: moving from the observed 0.483 to the conservative 0.70 moves the trial from 281 to 1,262 patients, a factor of 4.5. The event rate is the second lever, ranging from 0.183 in all-comers to 0.304 in the top 15%, roughly a factor of 1.7 in required patients. Accrual rate is the third, and the notebook sweeps it: at 40 sites, halving the per-site rate from 0.8 to 0.4 pushes the median from 39.5 to 79.0 months, while raising it to 1.5 pulls it to 21.1. A trial of this size is therefore most exposed, in order, to the effect size it assumes, the event rate it achieves, and the recruitment rate it sustains.

**Proportional hazards holds.** The Schoenfeld formula and every hazard ratio quoted here assume proportional hazards, so I tested it rather than asserting it. The scaled Schoenfeld residual test gives p = 0.939 for the signature, 0.654 for treatment, 0.775 for prior cardiovascular disease and 0.084 for age. Nothing crosses 0.05, so there is no evidence against the assumption, though age is the closest and would be worth watching in a real trial where the follow-up is longer.

**Two further caveats.** The threshold was chosen on the same cohort used to estimate the effect, so both the cut point and the subgroup HR are optimistically biased and should be locked on an independent dataset before a confirmatory trial. And the registry query is a snapshot of 600 records pulled on one day, with 350 of them carrying no phase label, so the competitive picture is indicative rather than exhaustive.
