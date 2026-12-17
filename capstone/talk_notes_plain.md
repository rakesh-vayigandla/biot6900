# Speaker notes, plain version (mirrors the notes in TB_Capstone_Talk.pptx)

Total about 1,100 words, roughly 7 minutes at a normal pace.

---

## Slide 1

[20 s]
Good morning, I'm Rakesh Vayigandla. This is my BIOT 6900 capstone, on tuberculosis drug resistance.

When we sequence a patient's TB, we look up each mutation in a reference catalogue to decide which drugs still work. For thousands of mutations that catalogue says "uncertain", and the clinic gets no answer. I built a prototype that ranks those uncertain mutations, using where the mutated residue sits relative to the drug.

---

## Slide 2

[30 s]
Here is how it works today. Sequence the patient's TB, get a list of mutations, look each one up in the WHO catalogue.

Three possible answers. R, cross that drug off. S, the drug should work. U, uncertain.

The sentence to hold onto for the rest of this talk: U is a statement about the evidence, not about the patient. Too few isolates have carried that mutation alone for anyone to grade it. It is not a quiet way of saying susceptible.

---

## Slide 3

[30 s]
Left chart, how often the catalogue returns U. Five percent for isoniazid, three for rifampicin, nine for moxifloxacin, which is worst because it is the newest drug with the least evidence behind it.

Right chart, how many of those uncertain calls were actually resistant in the lab. For isoniazid, 41 percent.

Left says the gap exists, right says it is dangerous. And an uncertain call gets treated as susceptible, so every one of those patients gets a drug that will not work.

---

## Slide 4

[45 s] Slow down here. This is the core idea.
The catalogue answers by counting patients. Of the isolates carrying this mutation and nothing else, how many survived the drug? Good question, but it needs a lot of patients. For a rare mutation there are not enough, so that route is closed.

So I ask a different question about the same mutation. Where does the mutated residue sit, relative to the drug bound in the target protein?

A drug works by physically occupying a site on its target. A mutation that reshapes that site breaks the drug. That is geometry, and geometry can be measured today, from one crystal structure, whether the mutation was seen twice or four thousand times.

---

## Slide 5

[35 s]
The data is CRyPTIC. 12,287 clinical isolates, each one sequenced and tested against real drug concentrations, so the mutations and the ground truth come from the same place.

Solo-mutation attribution is the design choice that matters most. A mutation only earns evidence from isolates where it is the only candidate for that drug. If two candidates are present you cannot tell which one caused the resistance, so I drop it.

And four crystal structures, one per target, each with the drug already bound. That is what lets me measure distance.

The table on the right is every feature the model sees. Six numbers per mutation.

IF ASKED, not on the slide:
- Numbering. PDB files do not always number residues the way the gene does. rpoB needed a +6 offset, which I derived two independent ways, from the structure and from the UniProt sequence. They agreed.
- Two evaluations, kept separate. 90 mutations for the method comparison, a separate 80 for the deliverable.

---

## Slide 6

[60 s] The central result. Give this the most time.
Each point is one mutation. Horizontal axis, distance from that residue to the bound drug. Vertical axis, the fraction of its isolates measured resistant.

For the three genes where the drug actually binds, the points collapse into an L. Close and resistant, or far and not. The top right corner is empty. Rho is minus 0.75 for rifampicin, minus 0.66 for inhA, minus 0.51 for moxifloxacin. In rpoB, 69 percent of mutations within 5 angstroms are resistant, against zero percent beyond 15.

The fourth panel is katG, and it does not do that. Rho is only minus 0.32.

That is the control, and it is the part I like most. Isoniazid is a prodrug. KatG does not bind it, KatG activates it. With no drug in the site the geometric argument should weaken, and it does. I predicted that before running it.

---

## Slide 7

[40 s]
Does structure actually buy anything?

Left chart. Sequence features alone, which include how often the mutation has been seen, give an AUC of 0.694. Structure alone gives 0.816. Geometry beats frequency, and frequency is already in the sequence block, so this is a real structural gain.

Right chart is the harder test. Train on two drugs, test on a third the model has never seen. Structure wins all three. For rifampicin, sequence is at chance and structure reaches 0.78. The rule transfers across drugs and protein folds.

---

## Slide 8

[35 s]
The honest split. Train only on mutations the catalogue is confident about, then apply the model to the uncertain ones. Their real phenotypes are never seen in training.

Sequence alone gives 0.682. Adding structure takes it to 0.758.

At a 0.5 threshold it flags 36 of the 80, and catches 12 of the 16 that genuinely cause resistance.

Note the dot at the bottom left. That is current practice, and it catches zero of 16. The comparison is not against a strong baseline, it is against nothing.

---

## Slide 9

[45 s]
Controls in both directions.

Negative controls, five lineage markers: inherited family tags, not resistance. The hard one is gyrA S95T, only 8.9 angstroms from the drug, but 5,000 isolates and 2.5 percent resistance. The model does not flag it.

Positive controls. I removed each of twelve textbook mutations from training entirely, refit, predicted. It recovered nine of twelve.

The three misses are all rpoB, and position 445 says why. Eight substitutions there get identical structural input but opposite phenotypes. H445Y is 99 percent resistant, H445N is 20. Structure describes a residue, not a substitution. Eighteen percent of my mutations sit at positions like that.

IF ASKED: where the catalogue is confident, my labels agree with it 87.5% of the time.

---

## Slide 10

[40 s]
So I tried the obvious fix. A protein language model describes a substitution, which is exactly what is missing, so I implemented ESM-2 rather than listing it as future work.

Every aggregate number improved. Pooled AUC 0.821 to 0.834. And I am not deploying it. It rescued none of the three rpoB misses it was added to fix, and lost two the deployed model catches.

Here is why. A language model scores how much a substitution disturbs the protein. A resistance mutation preserves function while excluding the drug. ESM-2 calls katG S315T unremarkable, and it is right, which is exactly why S315T is the commonest resistance mutation in TB.

---

## Slide 11

[40 s]
Let me state the limits myself.

Triage, not a verdict. Precision is 0.33, so two in three flagged mutations are false alarms. The output is a ranked list for a lab to test next.

The benchmark is small, 90 mutations, so the intervals are wide, and leave-one-drug-out is the number I would trust.

And the blind spot is real, and survived the obvious fix.

What it establishes: binding-site geometry carries real, transferable signal, it is available today for mutations too rare to count, and it degrades predictably where the drug does not bind, which is why I believe it. Against a practice that catches zero, a ranked list of 36 is worth testing. Thank you.

IF ASKED: the pipeline covers 49.6% of uncertain calls, so it is not a complete answer either.

---
