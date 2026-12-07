# Meeting script: reassessment (2026-12-01)

Goal: show what we tried, what it taught us, and decide together how to go forward. Not a results talk.
Slide numbers refer to `2026-11-10_hpc_update.pptx`. Everything else is backup.

## 1. Where we are (slide 1, then slide 3) — 3 min
- "The question: can the ventral cord model alone produce the crawling pattern? Dorsal and ventral alternate, with a wave running head to tail for forward and tail to head for backward."
- "We built the six-segment model, a score for how worm-like the muscle output is, and a body model (simple-worm) to see whether it crawls."
- "We let the HPC search 7 parameters (synapse and gap strengths, the two drives, the recovery current) for the best score."

## 2. What we tried (slide 12) — 5 min
- "The searches found better scores, but a better score did not mean better crawling. Our best crawler is an early point (×4, gen 100), not the best-scoring one."
- If asked about weights: "The first weights had no recorded rationale; we reran with equal weights. The ranking barely changed, and no new leader crawls better."

## 3. What one good solution taught us (slides 19, 20, 21) — 10 min
- Slide 19: "Each segment oscillates on its own. The travelling wave comes from coupling between neighbouring segments, mainly two gap junctions that link a cell in one segment to a different class in the next (VB–DB and AS–VA)."
- Slide 20: "Backward is sturdy: it survives 10% changes to any parameter. Forward is a narrow balance: 10% changes to excitation, forward drive or recovery strength reverse it."
- Slide 21: play the movies. "This is what that solution does in the body: forward and backward."

## 4. What this says about our approach (slide 22) — 5 min
- "The score misses things that matter: whether the segments are locked together, whether the waveform moves a body the right way, and whether a body crawls at all."
- "Our example: the best score from the newest search has a worm-like span but backs up in the body."
- "And everything in depth so far rests on one solution."

## 5. Options, then discussion (slide 23) — rest of the hour
Ask them; you do not need to have the answer.
- A. Fix the score (locking, waveform), then search again.
- B. Put the body in the loop and search on crawling directly. Ends held, or head at zero (one of you suggested zero)?
- C. A local search around the good solution, in the directions that made it sturdier.
- D. A standard battery of tests for every solution: what should it include?
- E. Model questions: is the worm's span band right for six segments? Proprioception? A muscle activation model?
- Close: "Which of these, in what order? Any data or constraints we should use?"

## Likely questions, short answers
- **Is the rhythm from pacemakers?** Every motor neuron class has a recovery current. A lone segment oscillates even with any one class removed, so the rhythm is shared, not one pacemaker.
- **How was the body driven?** The dorsal-minus-ventral muscle voltage at 18 positions, mapped onto a simple-worm rod on agar. There is no feedback from the body to the network yet.
- **Were parameters fitted to data?** No. The membrane comes from Yuval's model; the rest was hand-tuned, then searched.
- **Why only one solution?** It was the best crawler, and understanding it first tells us which tests to run on all of them. We plan to repeat this on others.
- **Caveats if pressed:** the rod time unit is assumed to be 1 s, the muscle activation is raw voltage, and the runs are on one machine (results can shift slightly between the Mac and Wulver).
