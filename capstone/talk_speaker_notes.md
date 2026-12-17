# Speaker notes: 7-minute capstone talk

Deck: *Structure-informed triage of uncertain TB resistance mutations*, 11 slides.

The scripts below are what the slide asides say, written out to be read aloud.
Full delivery runs about **8:45**. The seven-minute cut is at the bottom.

| # | Slide | Full | 7-min cut |
|---|---|---|---|
| 1 | Cover | 0:25 | 0:20 |
| 2 | The workflow today | 0:40 | 0:40 |
| 3 | How big the gap is | 0:50 | 0:35 |
| 4 | The idea | 0:45 | 0:45 |
| 5 | Data and features | 0:55 | 0:40 |
| 6 | Distance vs resistance | 1:00 | 1:00 |
| 7 | Does structure help | 0:55 | 0:45 |
| 8 | The deliverable | 0:55 | 0:45 |
| 9 | Controls | 0:55 | 0:40 |
| 10 | ESM-2 | 0:35 | 0:15 |
| 11 | Close | 0:50 | 0:35 |
| | **Total** | **8:45** | **7:00** |

---

## 1. Cover (0:25)

Hello, I am Rakesh. My capstone is on tuberculosis drug resistance.

The short version is this. When we sequence a patient's TB, we look each mutation up in a
reference catalogue to decide which drugs will still work. For a large number of mutations
that catalogue says "uncertain", and when it does, the clinician gets nothing at all. I
built a prototype that takes those uncertain mutations and ranks them by protein structure.

> Do not linger. Get to slide 2.

## 2. The workflow today (0:40)

Here is the workflow as it exists today. You sequence the patient's TB, you get a list of
mutations, and you look each one up in the WHO catalogue. Three possible answers. **R**
means that mutation is associated with resistance, so cross that drug off. **S** means it
is not, so the drug should work. And **U** means uncertain.

The crucial thing, and this is the sentence to hold onto for the rest of the talk, is that
**U is a statement about our evidence, not about the patient's bacterium.** A mutation
lands in U because too few isolates carried it, or because it was never observed without
another resistance mutation sitting next to it, so you cannot attribute the phenotype. It
does not mean the mutation is harmless.

## 3. How big the gap is (0:50)

So how big is this problem? The left panel is the uncertainty burden: the share of
isolate-drug pairs where the catalogue returns U. Nine percent for moxifloxacin, which is
the newest of the three drugs and so has the least evidence behind it.

The right panel is why it matters. Among the uncertain pairs my pipeline can cover, **41
percent** of the isoniazid ones are measured resistant in the lab. And because an uncertain
call is acted on as if it were susceptible, current practice catches none of them. That is
the gap this project addresses.

> **Know the difference, this is a likely question.** The right panel is the resistance
> rate among the uncertain pairs I *cover*, meaning those carrying a solo-attributable
> mutation in a gene I have a structure for. Coverage is 41.4 percent for isoniazid, 28.3
> for rifampicin, 64.1 for moxifloxacin, 49.6 overall. If instead you take *all* uncertain
> pairs, covered or not, the rates are 31.9, 11.3 and 21.3 percent. Both sets are in the
> report. Do not quote the second set while this figure is on screen.

## 4. The idea (0:45)

This is the core idea of the project, so this is the slide to slow down on.

The catalogue answers the question on the left: of the isolates carrying this mutation on
its own, how many survived? That is a good question, but it needs a lot of patients, and
for rare mutations there simply are not enough. That route is closed.

So I ask the question on the right instead: where does this mutated residue physically sit
relative to the drug bound in the target protein? Because a drug works by occupying a site
on a protein, and a mutation that reshapes that site breaks the drug. That is a geometric
claim. And **geometry needs one crystal structure, not four thousand patients**, which
means it works just as well for a mutation seen twice as for one seen four thousand times.

## 5. Data and features (0:55)

Briefly on the data and the features, because the design choices here are what make the
results defensible.

The data is CRyPTIC: 12,287 clinical isolates, each one both sequenced and phenotyped
against real drug concentrations. Critically, I use **solo-mutation attribution**. A
mutation only earns phenotype evidence from isolates where it is the only candidate for
that drug, because otherwise you cannot tell which mutation caused the resistance.

For structure I use four drug-bound crystal structures, one per target, and I measure
distance from the mutated residue to the bound drug in angstroms, how buried the residue
is, whether it lines a predicted binding pocket, and the chemical severity of the swap.
Frequency goes in as the sequence-only baseline so I can show the structural gain is over
and above what frequency already explains.

And there are two separate evaluations, which I want to flag now. The method comparison
uses 90 mutations labelled by measured resistance. The deliverable uses a harder, more
honest split: train only on what the catalogue is confident about, then apply to what it
cannot call.

## 6. Distance vs resistance (1:00), the central result

This is the central result of the project, and the one I am most confident defending.

Each point is one mutation. On the x-axis, how far that residue sits from the bound drug.
On the y-axis, the fraction of solo isolates measured resistant. For the three genes where
the drug actually binds, *rpoB*, *inhA* and *gyrA*, resistance falls away steeply with
distance. Spearman rho of minus 0.75 for rifampicin.

The fourth panel, *katG*, is the mechanistic control, and this is the part to draw
attention to. Isoniazid is a **prodrug**. It arrives inert, and KatG does not bind it,
KatG *activates* it. So there is no drug sitting in the *katG* site for a residue to be
near, and the geometric argument should weaken. It does: rho drops to minus 0.32.

What matters methodologically is that I wrote that prediction down in the design document
**before** adding *inhA* to the pipeline, and it held. So this is not a post-hoc story. It
is a stated boundary condition on when the method applies: it works on binding targets, and
it degrades on activators.

## 7. Does structure help (0:55)

Does the structure actually buy you anything? Sequence features alone, which includes how
often the mutation has been observed, give an AUC of **0.694**. Structure alone gives
**0.816**. So structure beats frequency by a wide margin, and since frequency is already in
the sequence block, this is a genuine structural gain over and above what frequency
explains.

Two things about the validation. First, the cross-validation is **grouped by mutation**, so
no mutation is ever in both the training and the test fold. That matters because the same
mutation appears many times in the raw data and ungrouped splitting would leak.

Second, and this is the test I am proudest of: **leave one drug out**. Train on two
targets, test on the third, which the model has never seen, with a different protein fold
and a different drug. AUC between 0.75 and 0.90. So the model has not memorised *rpoB*, it
has learned something general about binding-site geometry.

## 8. The deliverable (0:55)

This is the deliverable, under the most honest split I could design. I train only on the
mutations the catalogue is confident about, then apply the model to the ones it returns
uncertain for. The model never sees the measured phenotypes of the uncertain set.

Sequence alone gives an AUC of 0.682 on that set. Adding structure takes it to **0.758**,
so the structural gain survives the realistic split.

What that means in practice is the table. At a threshold of 0.5 the prototype flags 36 of
the 80 uncertain mutations and catches **12 of the 16** that genuinely cause resistance, at
the cost of 24 false alarms. Loosen to 0.3 and you catch 14 of 16.

I want to be straight about the baseline. Precision of 0.33 is not good in absolute terms.
But the thing it replaces catches **zero by construction**, because an uncertain call is
acted on as susceptible. So this is a triage list for a laboratory to test next, not a
verdict for a clinician to prescribe from.

## 9. Controls (0:55)

Controls, both directions.

The negative controls are five **lineage markers**: inherited quirks that mark which family
of TB you have and say nothing about the drug. They are kept in the data and excluded from
training, and the model must not flag them. The hard one is *gyrA* S95T, which sits only
8.9 angstroms from the drug, so the geometry is tempting, but it appears in over 5,000
isolates with only 2.5 percent resistance. It is not flagged.

For positive controls, the strict one is the third. I take 12 textbook resistance
mutations, remove each one from training entirely, refit the model, and predict it from
structure and chemistry alone with no frequency feature. **Nine of the twelve come back.**

And the three misses are the interesting part. All three are *rpoB*, and position 445
explains it. There are eight observed substitutions at that position. They all receive
exactly the same structural input: 3.12 angstroms, buried, same pocket. But six of them are
75 to 100 percent resistant and two are around 20 percent. **Structure describes a residue.
It does not describe which amino acid you swapped in.** Eighteen percent of my modelled
mutations sit at positions like that, and nothing else in the project would have surfaced
it. That is what the positive control bought me.

## 10. ESM-2 (0:35)

So we tried the obvious fix. Structure describes a residue; a protein language model
describes a substitution. ESM-2 is exactly the missing feature, and rather than list it as
future work I implemented it.

Every aggregate number got better. Pooled AUC 0.821 to 0.834, the deliverable 0.758 to
0.777, average precision up too. And **I am not deploying it.** The reason is the last
column. It rescued none of the three *rpoB* mutations it was added to fix, and it lost two
the deployed model catches, including *katG* S315T.

Here is why, and it generalises beyond this project. **A language model scores how much a
substitution perturbs the protein. A resistance mutation is one that preserves function
while excluding the drug.** Those are different things. ESM-2 rates S315T as unremarkable,
and ESM-2 is right: S315T is structurally well tolerated, and that is precisely why it is
the most successful resistance mutation in tuberculosis. A loss-of-function predictor was
being asked for a gain-of-resistance prediction.

Average ranking improved, recognition of the known mechanisms got worse, and the control
exists to catch exactly that trade. So I report both and ship the one that passes.

> **If running long, this is the slide to compress.** Two sentences: "We added a protein
> language model. It improved AUC but failed the positive control, because it scores
> perturbation and resistance needs preserved function."

## 11. Close (0:50)

Let me close by stating the limits myself rather than waiting to be asked. This is triage,
not a verdict. Precision at the working threshold is 0.33, so two out of three flagged
mutations are false alarms. The output is a ranked list for a lab to test next, not
something a clinician prescribes from. The benchmark is small, 90 mutations, so the
confidence intervals are wide and the leave-one-drug-out result is the one I would trust.
And the blind spot I just showed is real and unfixed.

What I think it does establish is three things. Binding-site geometry carries real signal
about resistance, and that signal **transfers** to drugs and protein folds the model has
never seen. It is available **today** for mutations that are far too rare to count patients
for. And it degrades **predictably**, on targets where the drug does not bind, which means
the method comes with a stated boundary rather than an unqualified claim.

Against a current practice that catches zero of those 16 by construction, a ranked list of
36 is worth a laboratory's time.

Thank you, happy to take questions.

---

## The seven-minute cut

Make these six cuts and the talk lands at 7:00 with the argument intact.

1. **Slide 1,** drop "For a large number of mutations... clinician gets nothing at all."
   Go straight from the one-line framing to "I built a prototype". Saves 5s.
2. **Slide 3,** drop the moxifloxacin sentence about it being the newest drug. Say the 41
   percent and move. Keep the coverage caveat in your head for Q&A, do not say it. Saves 15s.
3. **Slide 5,** drop the list of structural features. Say "four drug-bound crystal
   structures, and the key feature is distance from the residue to the drug." Keep solo
   attribution and keep the two-evaluations flag. Saves 15s.
4. **Slide 7,** drop the explanation of why grouping matters. Say "cross-validation grouped
   by mutation, so nothing leaks" and go to leave-one-drug-out. Saves 10s.
5. **Slide 9,** drop the *gyrA* S95T example. Say "five lineage markers, none flagged" and
   spend the time on position 445. Saves 15s.
6. **Slide 10,** use the two-sentence version in the box above. Saves 20s.

Do not cut slide 4 (the idea), slide 6 (the distance result), or the position 445 part of
slide 9. Those three are the talk.

## Three lines if you freeze

1. KatG does not bind isoniazid, it switches it on, so you can break it from anywhere.
   That is why the fourth panel is flat, and it is the control that makes this evidence
   rather than a story.
2. Precision is 0.33, which is why this is triage for lab testing and not a diagnostic. A
   false alarm costs a plate; a miss costs a patient.
3. The transfer failure is the finding. It tracks the protein's relationship to the drug,
   and it tells you which targets this approach should be used on.
