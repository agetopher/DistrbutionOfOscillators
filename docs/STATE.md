# State (2026-12-19)

## Current object
**MILESTONE CLOSED — 7-parameter homogeneous fictive campaign complete (`0 / 125,829` steady full-span bidirectional solutions across `×4`, `×10`, and `×15`, including `pop 100` + dithered DE).** All five ground-up `×10` and `×15` runs funneled into the exact same narrow central parameter valley (with zero outer-shell `×15` optima). Ready to move to Phase 4: unlocking the first minimal biological mechanism in `src/model.py`.

## In flight
- No active Wulver jobs, subagents, or background tasks.
- `testing` = `0f0f4f0` + this milestone commit (`docs/STATE.md`, `docs/HANDOFF.md`; local only, not pushed).

## Last results (each with tested scope)
- **Milestone — Pinned central valley of the 7-param homogeneous ground-up loss (5 Wulver runs: P3 `×10`, P3b `×10` s0/s1 gen 1000, P3c `×10` & `×15` `pop 100` dithered):**
  - `G_syne 0.091–0.111 nS` (`1.3–1.6×` def), `G_syni 0.162–0.247 nS` (`3.2–4.9×`), `G_gap 0.020–0.029 nS` (`0.65–0.96×`), `I_AVA 7.56–9.36 pA` (`2.5–3.1×`), `I_AVB 6.19–7.66 pA` (`2.5–3.1×`; stable ratio `I_AVA/I_AVB ≈ 1.20–1.25`), `tau_w 1717–2333 ms` (`4.3–5.8×`), `g_w 1.33–1.67 nS` (`1.3–1.6×`).
  - **Empirical ceiling (`125,829` steady candidates across Phases 2, 3b, 3c):** **`0 / 125,829`** achieved both `AVB > +0.30` and `AVA < −0.30` steadily, while single-direction waves readily hit `+1.176` (AVB) and `−1.751` (AVA) in opposing `G_syni`/`G_gap`/`g_w` regimes.
  - **Best steady 90 s bidirectional homogeneous crawler:** P3c `×10 pop 100` gen 300 (`J = 1.331`, `tau_w = 1736 ms`, `0/24` 90 s fails, `pd ≤ 0.006`), crawling right-way under **both** `held` (`+0.030 / −0.039 L/s`) and `zero` (`+0.062 / −0.100 L/s`, str `0.40/0.50`) at `P/A = +0.170 / −0.185`.
  - **Methodological safeguards locked in:** 90 s `duration` check (catches `tau_w > 2 s` 30 s transient exploits), SciPy dithered DE (`pop = 100`, `--mutation 0.5,1.0`), rhythm-guarded `simple-worm` readout.
- **Living NotebookLM overview:** `docs/overview/2026-12-17_DoO_Project_Overview.pdf` (`v1.1`, editable `.tex` + `build_pdf.sh`).

## Next (ordered)
1. **Phase 4 — Model expansion:** Choose the first minimal biological mechanism in `src/model.py` to unlock beyond the 7 homogeneous parameters (running with `pop 100` + dithered DE + a slow-`tau_w` transient guard).
2. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- First biological mechanism for Phase 4: **(a)** decoupled `G_gap_intra`/`G_gap_inter` + 4 inter-segment gap motifs (`w_ASVA_1/2, w_DBDB, w_VBDB`), **(b)** proprioception (`g_B, g_A, tau_b`, with/without gating), or **(c)** smooth `drive_gradient`.
- Slow-`tau_w` transient guard: cap `tau_w ≤ 1800 ms` or evaluate a later window (`20–40 s` / `30–50 s`) when large `tau_w` is allowed.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; always convert AVA sign so `+ = forward (head-first)` and `− = backward (tail-first)` in summaries/plots/movies.
- Always run 90 s `duration` alongside 30 s `baseline`; DE cannot prove mathematical global optimality (`0 / 125,829` is empirical exploration).
