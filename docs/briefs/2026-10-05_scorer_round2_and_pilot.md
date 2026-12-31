# Brief: scorer round two (review fixes) and pilot sweep (2026-10-05)

**Branch:** `hpc`, from `3b498db` (worktree `../DistrbutionOfOscillators-hpc`). Commit locally, never push.
**Inputs:** round-one brief `docs/briefs/2026-10-05_scorer_scaffolding.md` (in the main checkout) and the
reviewer findings summarised below. Same rules as round one: every choice is a named `ScoreConfig`
setting with a default; no scientific decisions; no traces stored.

## A. Measurement fixes (decided by Chris)

1. **Slow-drift guard (reviewer H1).** Configurable, defaults in brackets:
   - `detrend` [`"linear"`; also `"none"`]: remove the trend from each trace before the spectrum.
   - `min_cycles` [2.0]: a run with `frequency_hz * analysis_s < min_cycles` is **not rhythm** (failure reason `too_few_cycles`).
   - Run length stays `duration_ms` / `analysis_ms` [30 s / 20 s], so the effective floor is 0.1 Hz by default; `f_min_hz` stays 0.05.
   - Synthetic tests: pure exponential relaxation → not rhythm; 0.8 Hz rhythm + large drift → frequency 0.8 Hz.
2. **Alternation loss (reviewer M2).** Chris: flag when **most** segments lose it.
   - Per segment, folded D−V phase $\phi_s$; a segment has lost alternation if $|\phi_s - 0.5| >$ `alternation_threshold` [0.25].
   - `alternation_flag` if the fraction of such segments > `alternation_fraction` [0.5]. Failure reason `alternation_lost`.
   - Keep `harmonic_flag` as a backup check (also a failure).
   - **Frequency** from the segment with the largest D−V fundamental swing, not segment 0 (record which segment as `frequency_segment`). `cycle_metrics` uses that segment too.
   - Synthetic tests: in-phase lock with unequal heights → flagged; one segment in-phase, rest antiphase → not flagged; 4 of 6 in-phase → flagged; head segment cancelling exactly but body intact → frequency from the body, no false harmonic flag.

## B. Plain bugs (reviewer M1, M3, M4, L1–L5)

- **M1:** `command_terms` / `failure_reason` coerce flags (Python bool, `np.bool_`, strings "True"/"False") and numeric strings. Test: write rows to CSV, read back with `csv.DictReader` and with pandas if present, re-score → identical J.
- **M3:** rows record numpy and scipy versions, BLAS vendor/version (`threadpoolctl.threadpool_info()` if available, else `np.show_config`-derived string), platform, CPU. `rerun` warns when `git_commit` differs from HEAD; `+dirty` should count untracked files under `src/`.
- **M4:** `ScoreConfig.__post_init__` validates: weights ≥ 0, penalty finite and > 0, bands lo ≤ hi, thresholds in range. Cap UI at `ui_cap` [0.4] wherever it enters J, so no valid run can approach the penalty.
- **L1:** coerce every numeric field to float (and `ensemble_k` to int) before hashing.
- **L2:** two hashes: `metric_hash` (settings that change the stored metrics) and `objective_hash` (weights, penalty, bands, ensemble, UI handling). `rerun` checks only `metric_hash`; re-scoring a row under new objective settings must work.
- **L3:** canonicalise gap-weight keys in `parse_gap_weights` (sorted, no leading zeros, duplicates rejected).
- **L4:** document the κ-state change for gated nonzero-gain runs in DEV_LOG.
- **L5:** fix the `objective` docstring on penalty/K; note in the `graded_metrics` module docstring that the campaign uses the D−V frequency rule; make IC identity canonical (`rest` ignores seed; `rand3` ≡ `("rand", 3)`).

## C. UI handling: options only, default unchanged

Chris has not decided. Add `ui_gate="max_outside"` (UI counted everywhere; outside the band the term is `ui_cap`) and `ui_gate="off"` (UI recorded, not in J). Default stays `"in_band"`. Add a monotonicity test showing `max_outside` has no upward jump at the band edge.

## D. Pilot sweep script

`experiments/campaign/pilot_sweep.py`: one parameter at a time around the current model (all `w`, canonical), both commands.

- Parameters and ranges (9 values each, canonical included): $G_{syne}$, $G_{syni}$ 0.5–2×; $G_{gap}^{intra}$, $G_{gap}^{inter}$ 0–2× of 0.03 nS; `w_ASVA_1`, `w_ASVA_2`, `w_DBDB`, `w_VBDB` 0–2; $\tau_w$ 200–1500 ms; $\beta$ 1.0–1.5; $I_{AVA}$, $I_{AVB}$ 1.5–6 pA (each only under its own command); command gradient −0.2 to +0.2; $g_B$ 0–0.5 pA/mV (ungated). Take bounds from the HPC campaign table; if a name differs in `CampaignParams`, map it and say so.
- ICs: `rest` + 2 seeded random starts (configurable). Exact solver. `--n-jobs`.
- Output: rows CSV in a new dated `results/campaign/pilot_sweep_<date>/`, plus one summary figure: one column per parameter, rows = P/A, frequency, alternation (mean $|\phi-0.5|$), 1 − R², cycle CV; AVA and AVB as two colours; spread across ICs as error bars; failures marked by reason. Canonical value marked on each axis.
- **Run it once** after A–C pass and report the runtime, failure counts by reason, and the figure path.

## Acceptance

1. All fast tests pass (report count); 6 slow reference tests pass with `DOO_SLOW=1` and 1 BLAS thread.
2. Legacy config still reproduces AVA −0.2124060963, AVB −0.2557360254.
3. Every synthetic test in A and B passes; the CSV re-scoring test passes.
4. Noise-floor rows from round one re-score under the new code without failures (they are all genuine rhythms) — report any that now fail and why.
5. Pilot sweep ran; report as in D.

## Out of scope

Choosing UI handling, K, a cycle-CV term, bands, or weights; runners/SLURM; simple-worm. No vault, `main` or `testing` edits.
