# State (2026-12-17)

## Current object
**Phase 3c (`pop 100`, dithered `mutation 0.5,1.0`, `×10` and `×15`) completed and definitively closed the 7-parameter homogeneous DE exploration loophole (`0 / 125,829` steady bidirectional full-span solutions).** Built a living, dated 10-page NotebookLM overview PDF (`docs/overview/2026-12-17_DoO_Project_Overview.pdf` + editable `.tex` source & rebuild script). Ready to unlock the next minimal biological mechanism in `src/model.py` once Chris chooses it.

## In flight
- No active Wulver jobs, subagents, or background tasks.
- `testing` = `8d46634` + this commit (`docs/overview/`, `docs/STATE.md`, `docs/HANDOFF.md`; local only, not pushed).

## Last results (each with tested scope)
- **Phase 3c (`pop 100 ≈ 14D`, dithered `F ∈ [0.5, 1.0]`, 300 gens, `100/100` finite, `results/phase3c_pop100_2026-12-17/`):**
  - **`×10 pop 100` (`J = 1.331`, med `1.480`, `std/mean 0.056`):** `G_syne 0.091, G_syni 0.212, G_gap 0.0234, I_AVA 7.61, I_AVB 6.19, tau_w 1736, g_w 1.33`. **0/24 failures over 90 s** (`pd ≤ 0.006` at `70–90 s`, `P/A = +0.170 / −0.185`). First genuinely steady 90 s limit cycle crawling the right way in both directions under **both** boundary extensions (`70–90 s`, `+ fwd / − bwd`): **AVB `+0.030` held / `+0.062` zero (str 0.40)**; **AVA `−0.039` held / `−0.100` zero (str 0.50)**.
  - **`×15 pop 100` (`J = 1.432`, med `1.690`, `std/mean 0.049`):** `G_syne 0.095, G_syni 0.162, G_gap 0.0196, I_AVA 7.56, I_AVB 6.29, tau_w 1717, g_w 1.37`. **0/24 failures over 90 s** (`pd = 0.000`, `P/A = +0.194 / −0.141`). Funneled into the exact same central valley — **zero** better basins found in the outer `×15` shell.
- **Definitive 7-param homogeneous empirical ceiling (`125,829` steady candidates across `×4`, `×10`, `×15`, Phases 2/3b/3c):** **`0 / 125,829`** achieved both `AVB > +0.30` and `AVA < −0.30` steadily (lone `>|0.25|` outlier `g26m24` had `J = 4.34`, `AVA f = 1.94 Hz`, `AVB asym = 0.47`, heavy drift), while single-direction waves easily reached `+1.176` (AVB) and `−1.751` (AVA).
- **Living NotebookLM overview (`docs/overview/`):** `DoO_Project_Overview.tex` + `build_pdf.sh` → `2026-12-17_DoO_Project_Overview.pdf` (`v1.1`, 10 pages, complete Oct–Dec chronology, equations, loss spec, landmark table, and Phase 3c results).

## Next (ordered)
1. Pick the first minimal biological mechanism in `src/model.py` to unlock beyond the 7 homogeneous parameters (using `pop 100` + dithered DE + a slow-`tau_w` transient guard).
2. **[For Vault — Winter Break]** Signal-processing & slender-body mechanics study plan (`docs/HANDOFF.md` `2026-12-08 11:00`).

## Decisions waiting for Chris
- Which biological mechanism to unlock first: **(a)** decoupled `G_gap_intra`/`G_gap_inter` + 4 inter-segment gap motifs (`w_ASVA_1/2, w_DBDB, w_VBDB`), **(b)** proprioception (`g_B, g_A, tau_b`, with/without gating), or **(c)** smooth `drive_gradient`.
- Slow-`tau_w` transient guard: cap `tau_w ≤ 1800 ms` or evaluate a later window (`20–40 s` / `30–50 s`) when large `tau_w` is allowed.

## Caveats to remember
- `src/body.py` returns `+ = commanded direction`; always convert AVA sign so `+ = forward (head-first)` and `− = backward (tail-first)` in summaries/plots/movies.
- Always run 90 s `duration` alongside 30 s `baseline` on finalists.
- DE cannot prove mathematical global optimality; state `0 / 125,829` honestly as empirical exploration across `×4`, `×10`, and `×15`.
