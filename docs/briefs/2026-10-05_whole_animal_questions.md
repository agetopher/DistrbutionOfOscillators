# Brief 2026-10-05: whole-animal questions, first runs

From the vault coordinator (cc). Vault note: "A whole-animal DoO paper asks where oscillators must sit and what sets wave direction".
Quṭb questions served: **level** and **coherence** (does the six-segment wave follow from the segment?), then recoverability (DE).

Chris's call (10/5): the paper should rest on full-model simulations, not only the single segment. The single-segment results become one figure. Four paper questions:
1. Where must the intrinsic oscillators be? (128 = 2^7 class-level placements)
2. What sets wave direction and wavelength? (phase-chain reduction vs full model)
3. Does the command alone reverse the wave? (AVB forward, AVA backward, same wiring)
4. Do the model's ablations match experiments?

## Task A (do first): baseline placement atlas at canonical parameters

No optimization yet. Purpose: see which placements are even near the target before DE runs on HPC.
- Definition: a class is an **oscillator** if its cells keep the bistable current and recovery w; otherwise its cells are leak-only via the existing `passive_indices=` in `network.rhs_vw` (same treatment as the passive muscles). Muscles stay passive in every run.
- For each of the 128 subsets of classes 1–7 (AS, DA, DB, DD, VD, VB, VA), run the full six-segment network at the canonical AVA and AVB operating points (see `docs/` canonical parameter note), from rest plus 2 random initial conditions.
- Score each with the existing graded metrics: frequency, D−V swing, D−V phase, segment phase profile (wave span in cycles, sign = direction, R²). Record whether the run is rhythmic at all.
- Output: `results/placement_atlas_canonical/` with one CSV (placement × drive × IC × metrics) and one summary figure (placements sorted by D−V swing, coloured by wave direction). README with the command that regenerates it.
- Report: which placements oscillate; the minimal rhythmic sets; classes whose loss always kills rhythm; whether any placement gives an anterior→posterior wave under AVB.

## Task B (after A, or in parallel if cheap): segment phase response curve

For the single segment at canonical AVA and AVB: the phase response curve of the D−V rhythm to a brief current pulse into the inter-segment coupling targets. Then the interaction function H for two adjacent segments with the actual (symmetric) coupling, and the lag per segment it predicts for a chain of six. Compare with the full network's measured lag (9/30: AVB about −77 ms per segment, posterior→anterior). Agreement or disagreement is the result.

## Rules

- Do not commit over the uncommitted passive-muscle work on `testing` without checking with Chris; commit it first if he agrees.
- Same-side DD/VD → muscle inhibition is an open audit item; note it in the README, do not change it.
- Log results in the repo's usual run/log docs; return a summary of at most 15 lines to the vault via the vault sync pipeline.
- Claims stay scoped to canonical parameters and the placements tested. Canonical-parameter failure does not mean a placement is infeasible; that is DE's job.
