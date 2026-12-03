# Multimodal Fusion for Five-Year Survival in Breast Cancer

## Where you combine matters more than whether you combine

Rakesh Vayigandla · BIOT 6900 · Computational Lab 11 · December 2026

---

## 1. Data source, stated first

The assignment specifies TCGA-BRCA, and `load_cohort()` is written to prefer a bundled cohort file at `data/brca_multimodal.npz`. That file was not distributed with the assignment, so the loader falls through to its synthetic stand-in and the notebook prints, as its first output:

```
DATA SOURCE: SYNTHETIC STAND-IN (not real data)
```

This is the same source the Notebook 2 demonstration ran on, whose own output carries the identical banner. I have not disguised it, and Section 7 states precisely which of my conclusions survive the substitution and which do not. Everything else in this report is a faithful account of what the pipeline produced.

## 2. Target, and why survival is a multimodal question

I set `TARGET = "survival"`: alive against deceased at five years, 456 positive of 950 patients (48.0%). Two reasons.

The first is that survival is the only one of the three options that is genuinely multimodal here. Subtype and stage are largely *defined* by information sitting in the clinical table, so a model predicting them is doing retrieval rather than integration, and `clinical_features()` has to delete the defining column to keep the task honest at all. Survival has no such column. It is a downstream outcome that no single modality determines, which is the situation fusion exists for.

The second reason is that it keeps Part D defensible. The clinically meaningful subgroup cut in breast cancer is PAM50 subtype. Had I predicted subtype, breaking performance out by subtype would be circular by construction, and the ten points attached to that analysis would be measuring nothing. Survival keeps the target and the subgroup axis independent.

Clinically the question is real: a five-year prognosis drives adjuvant chemotherapy decisions, and the three modalities carry different kinds of evidence. Expression reports what the tumour cells are transcribing, the slide reports tissue architecture and immune context, and the clinical block reports stage and nodal burden. A prognosis built on one of them is answering with a third of the available information.

## 3. Cohort, missingness, and leakage control

Expression and clinical data cover all 950 patients; imaging covers 616. Imaging is the scarce modality, so the matched cohort that can be fused on is **616 patients, and 334 (35.2%) drop out**.

Losing a third of a cohort is worth checking rather than assuming, because complete-case analysis is only safe when missingness is unrelated to the outcome. The label rate is **48.0% in the full cohort, 47.9% in the matched cohort and 48.2% among the dropped patients**, so the dropout is not selecting on survival and the matched cohort is not prognostically skewed. Section 7 returns to why that reassurance is weaker than it looks.

On leakage, which the rubric treats as a pass or fail condition: every transform is fitted on the training rows alone. `prep()` fits `StandardScaler` and then `PCA` on the 431 training patients and only applies them to the 185 test patients, and I call it once per modality after the split rather than reducing anything beforehand. Expression goes from 800 dimensions to 50 principal components and imaging from 128 to 24, while the 6 clinical features are standardized and left intact, so an 80-dimensional early-fusion vector carries all three modalities at comparable width instead of letting 800 genes drown 4 clinical variables. The train and test splits are 47.8% and 48.1% positive, so stratification held. The mean imputation in Section 6 also uses the training mean, never a statistic computed on the test set.

## 4. The scoreboard

![**Figure 1.** Test AUC for all six strategies on 185 held-out patients. Grey bars are single modalities, the dotted line marks the best of them, and the red bars are the two fusion strategies that combine before the model rather than after it. Late fusion sits on the dotted line.](figures/scoreboard.png)

| Strategy | Test AUC | Against best single |
|:--|:--:|:--:|
| genomics only | 0.712 | |
| imaging only | 0.599 | |
| clinical only | 0.559 | |
| late fusion | 0.716 | +0.004 |
| **early fusion** | **0.831** | **+0.119** |
| joint fusion | 0.815 | +0.103 |

**Did fusion help? Only some of it did.** Late fusion scored 0.716 against the best single modality's 0.712. After combining three sources of evidence it recovered four thousandths of AUC, which is indistinguishable from noise at this sample size. Taken alone it would support the conclusion that these modalities carry redundant information and that fusion is not worth the engineering. Early fusion, on exactly the same inputs and the same split, gained 0.119. The question the scoreboard answers is therefore not whether to fuse but **where**, and the two answers differ by a wide margin.

**Why the gap exists, methodologically.** Late fusion fits one model per modality and averages their predicted probabilities. Each model sees its own block and nothing else, so the only thing an average can combine is evidence that each modality already expresses on its own. If predictive signal lives in the *relationship between* two modalities, no per-modality model can represent it, and averaging cannot reconstruct it afterwards. The information is destroyed at the moment each model reduces its block to a single probability. Early and joint fusion place the raw blocks in front of one model, so a hidden unit is free to form a term combining a gene component with an image component, and the interaction becomes learnable.

This cohort is built with exactly that structure. The generator composes risk from complementary main effects in each modality plus a **cross-modal interaction term, `1.25 * g_x * i_x`**, a product of a gene signature and an image signature that is predictive only jointly. Each factor has mean zero and carries almost no signal by itself. Late fusion recovers the main effects, which is why it reaches 0.716 rather than chance, and is structurally blind to the product, which is why it stops there.

**Why this is biologically the right worry.** The real analogue is not exotic. A proliferation signature may be prognostic only in tumours whose slides show low stromal content, or an immune expression programme may matter only where the slide shows the lymphocytes are actually inside the tumour rather than stranded at its margin. In each case risk is a product, not a sum: the expression result means one thing in one morphological context and something else in another. A late-fusion system cannot express the sentence "this signature matters, but only when the tissue looks like that", no matter how good its two component models are. That is a limit of the architecture rather than of the data.

**Joint fusion placed slightly below early fusion** (0.815 against 0.831), which is worth not over-reading. Joint is the more expressive model, with per-modality encoders trained end to end with the head, and it should in principle dominate. It is also trained from scratch by plain gradient descent on 431 patients with a fixed learning rate and step count, while early fusion hands 80 features to a well-tuned optimizer. The sensible reading is that at this sample size the extra flexibility is not yet paying for the extra estimation burden. More expressive architectures need more data before their advantages appear, and 431 training patients is not much.

## 5. Subgroups, and where the model is least trustworthy

Breaking the early-fusion model out by PAM50 subtype, with a 2,000-sample bootstrap interval on each estimate:

| Subtype | n | positives | AUC | 95% CI | CI width |
|:--|:--:|:--:|:--:|:--:|:--:|
| Basal | 43 | 28 | 0.805 | 0.662 to 0.921 | 0.260 |
| Her2 | 25 | 12 | 0.872 | 0.699 to 0.993 | 0.295 |
| LumA | 78 | 33 | 0.805 | 0.707 to 0.899 | 0.192 |
| LumB | 39 | 16 | 0.891 | 0.773 to 0.978 | 0.206 |

**Basal and LumA are tied at the bottom at 0.805, and LumB is highest at 0.891**, a spread of 0.087. The honest finding, though, is the one the bootstrap supplies: **the intervals overlap heavily, so that ranking is not statistically resolved.** The Basal interval runs from 0.662 to 0.921 and the LumB interval from 0.773 to 0.978. I cannot claim from 185 test patients that this model is worse for Basal patients. I can only report that I am unable to certify it is not.

Her2 deserves an explicit flag. With **25 patients and 12 events** it sits exactly at the minimum I set, and its interval spans 0.699 to 0.993, nearly 0.3 of AUC. Its apparent strong performance is close to meaningless, and I would not report that number to anyone without the interval attached to it.

What this means for a patient is less about the point estimates than about what has not been established. A Basal patient receiving a risk score from this model is receiving a number whose reliability in people like her has been measured on 43 patients, with a confidence interval wide enough to include performance that would be unacceptable in clinical use. Basal disease is also the subtype where prognosis carries the most weight, since it is the group with the fewest targeted options and the most aggressive course, so it is precisely the group where an uncertified model does the most damage. The correct response is not to distrust the Basal prediction specifically but to refuse deployment until each subgroup has a validation set large enough to produce an interval worth reading, which means hundreds of patients per subtype rather than dozens.

## 6. Missing modality, and what I would deploy

Simulating the entire test set arriving with no slide:

| Strategy | Full | Without imaging | Change |
|:--|:--:|:--:|:--:|
| late fusion, drop the vote | 0.716 | 0.691 | -0.025 |
| early fusion, impute the block | 0.831 | 0.762 | -0.069 |

The two architectures fail in different ways. Late fusion simply holds a vote: the imaging model does not contribute and the average is taken over the two remaining probabilities. Nothing is invented and the degradation is mild. Early fusion cannot do this, because its input is a fixed-width 80-dimensional vector and the 24 imaging columns must contain something, so they are filled with the training mean. That is a real cost, and early fusion loses almost three times as much AUC.

**I would still deploy early fusion**, and the table is the reason. Early fusion with an imputed imaging block scores 0.762, which beats late fusion both without a slide (0.691) and with one (0.716). The architecture that degrades worse is still ahead after degrading, because it started so far in front. Choosing late fusion to obtain graceful degradation would mean accepting a worse model in every scenario, including the one it was chosen for.

What I would give up is transparency, and this is the part that needs engineering rather than acceptance. Late fusion's failure is legible: a vote is missing and the system knows it. Early fusion's failure is silent. It returns a confident-looking probability computed from a vector that is 30% fabricated, and nothing in the output distinguishes that patient from one with a complete workup. Deployed naively that is the more dangerous system, not because it is less accurate but because its errors are invisible.

So the deployment I would actually argue for is early fusion carrying a mandatory modality-availability flag on every result, so that no score is returned without stating which inputs were real. Beyond that, if slides were missing often enough to matter, the right answer is not imputation at all but a **second model trained on genomics and clinical data alone**, selected at prediction time by which modalities are present. That model would be trained on the data it will actually see rather than asked to interpret a mean vector it never encountered during training, and it removes the fabrication entirely. Imputation is the correct fallback for an occasional gap, not an architecture for a clinic where a third of patients have no slide.

## 7. One honest limitation

**The cohort is synthetic, and I can read its generating equation.** The cross-modal interaction that drives this entire report, the `1.25 * g_x * i_x` term, was placed there deliberately, and I know its coefficient, which modality carries each factor and which columns they occupy. That makes the demonstration clean and the conclusion narrow. What I have shown is that **this pipeline detects interaction-driven multimodal signal when it is present, and that late fusion misses it**. I have not shown that five-year survival in TCGA-BRCA is interaction-driven. On real data the early-versus-late gap could be substantially smaller, or absent, and would have to be measured rather than assumed. The architectural argument in Section 4 holds regardless, since it is a statement about what averaging probabilities can represent, but the magnitude 0.119 is a property of a simulation.

Two further limitations follow from the same source. The missingness check in Section 3 passed because the generator drops slides at random, which is the one circumstance under which complete-case analysis is safe. Real slides go missing for reasons correlated with institution, specimen quality and stage, so that 35.2% dropout would need re-examining rather than clearing on a label-rate comparison. And every AUC here rests on a single 70/30 split, with the overall early-fusion interval running from 0.773 to 0.887. Differences smaller than roughly 0.05 should not be interpreted, which is a further reason to treat the early against joint ordering as unresolved rather than as a result.
