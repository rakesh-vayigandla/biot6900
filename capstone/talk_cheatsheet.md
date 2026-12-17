# Talk cheat sheet

Do not memorize sentences. Learn Part 1 and Part 2. That is the whole talk.
The slides carry the detail. You carry the argument.

---

## Part 1: The talk in 11 sentences, one per slide

This is the only thing you actually have to learn. If you know these in order, you can
talk for seven minutes without notes, because each one obviously leads to the next.

1. **Cover.** I worked on tuberculosis drug resistance.
2. **Workflow.** You sequence the patient's TB, look each mutation up in the WHO
   catalogue, and get back R, S, or U.
3. **The gap.** U means we lack evidence, not that the mutation is harmless, and an
   uncertain call gets acted on as if the drug will work.
4. **The idea.** If there is no evidence to count, use the protein structure instead:
   is the mutation sitting where the drug binds?
5. **Data.** 12,287 clinical isolates with measured resistance, plus four crystal
   structures with the drug actually bound.
6. **Distance.** It works: the closer a mutation is to the drug, the more resistant it is.
7. **Model.** Structure beats sequence frequency, and it transfers to a drug the model
   has never seen.
8. **Deliverable.** On the 80 mutations the catalogue cannot call, it flags 36 and
   catches 12 of the 16 that are really resistant. Current practice catches zero.
9. **Controls.** It ignores the decoys and rediscovers 9 of 12 textbook mutations from
   scratch, and the 3 it misses are all at one position, which exposed the blind spot.
10. **The blind spot.** Structure describes a residue, not which amino acid you swapped
    in. I tried a language model to fix it, the averages improved, it failed the control,
    so I did not deploy it.
11. **Close.** This is triage, not a verdict, but against a baseline of zero a ranked
    list of 36 is worth a lab's time.

Read that list out loud five times. That is most of your preparation done.

---

## Part 2: Eight numbers

Know these cold. Everything else on the slides you can just read off the screen.

| Number | What it is |
|---|---|
| **12,287** | isolates in the dataset |
| **0.82 vs 0.69** | AUC with structure vs sequence alone |
| **0.90** | AUC on moxifloxacin, a drug held out entirely |
| **80** | uncertain mutations in the deliverable, 16 truly resistant |
| **36 and 12** | flagged, and caught of the 16 |
| **0** | what current practice catches |
| **0.33** | precision, so 2 of 3 flags are false alarms |
| **9 of 12** | textbook mutations recovered in the strict positive control |

If a number leaves your head mid-talk, say "roughly" and keep going. Nobody is
checking your decimals.

---

## Part 3: One line to open each slide

Say the line, then talk to whatever is on the screen. You do not need more than this.

1. "My capstone is on tuberculosis drug resistance."
2. "This is the workflow as it exists today."
3. "So how big is the problem?"
4. "Here is the idea."
5. "Two ingredients: measured resistance, and crystal structures."
6. "Does it actually work? Yes, and the exception is the interesting part."
7. "Here it is as a model."
8. "Now the actual deliverable."
9. "Controls, in both directions."
10. "So we tried the obvious fix."
11. "Let me state the limits myself."

---

## Part 4: Q&A, six likely questions

Two sentences each. Do not rehearse these word for word, just know the shape.

**"Precision of 0.33 is poor. Why is this useful?"**
Because the thing it replaces catches zero by construction, since an uncertain call is
treated as susceptible. A false alarm costs a lab plate; a miss costs a patient.

**"Your language model scored better. Why not deploy it?"**
Every average improved but it failed the positive control: it rescued none of the three
mutations it was added to fix and lost two the current model catches. Average ranking
improved while recognition of known mechanisms got worse, and that is exactly the trade
the control exists to catch.

**"Why does the method fail on katG?"**
Because KatG does not bind isoniazid, it switches it on, so you can break it from
anywhere in the protein and distance means nothing. That failure is the control that
makes this evidence rather than a story.

**"90 mutations is a small benchmark."**
Agreed, the confidence intervals are wide. That is why the number I trust most is
leave-one-drug-out, where the model is tested on a drug and a protein fold it has
never seen.

**"What is the biggest weakness?"**
Position 445 in rpoB. Eight different substitutions there get identical structural
input, 3.12 angstroms and buried, but six are highly resistant and two are not, and
18 percent of my mutations sit at positions like that.

**"Why not just wait for more data?"**
Rare mutations may never accumulate enough isolates to leave the uncertain bucket.
Structure is available the first day you see the mutation.

---

## Part 5: If you freeze

Say one of these. Any of them buys you ten seconds and sounds deliberate.

1. "The key point on this slide is that uncertain is a statement about our evidence,
   not about the patient."
2. "The comparison here is not against a strong baseline. It is against zero."
3. "The failures are the part I find most interesting, so let me take that one."

---

## How to spend today

- **30 minutes.** Read Part 1 out loud until you can say all 11 without looking.
- **45 minutes.** Open the deck. Click through and talk to each slide using Part 3.
  Do this three times. It will be rough the first time and fine the third.
- **20 minutes.** Read Part 4 once, then have someone ask you the six questions.
- **Then stop.** You know this project better than anyone in the room. Go to sleep.

The long version with full wording is in `talk_speaker_notes.md` if you want to look
something up. Do not try to learn it.
