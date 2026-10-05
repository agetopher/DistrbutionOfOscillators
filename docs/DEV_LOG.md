# Dev log

## 2026-10-05 — hpc: campaign build steps 1–4 (dev agent)

Brief: DoO HPC campaign steps 1–4 (`src/campaign/`: params, model, metrics, score). Base 65b3f39, branch `hpc`.

- Built `CampaignParams` + `apply`, vectorized proprioception wrapping `network.rhs_vw`, metrics
  (P/A, R², UI, D−V phase, cycle CV, unwrap flag, rhythm/latched/silent), `score`/`objective`.
- A1/A2 reproduced on the exact code path (default): control AVA −0.21241, AVB −0.25574;
  w_ASVA_1=0 AVB −0.03200; g_B=0.2 AVB +0.18893, AVA +0.57957.
- Finding: the 10/5 CSVs were made with one BLAS thread per joblib worker. With default threads the
  committed knockout script gives AVA control −0.2878 (2 threads: −0.2195). `score` now pins BLAS to
  one thread. AVA control span is roundoff-sensitive; AVB is not.
- A3 not met: 30 s proprioception run 25.0 s (loop) → 20.2 s (vectorized, exact path) → 8.4 s with
  `fast=True` (analytic Jacobian; not bit-identical; AVA control −0.2705). Floor is BDF step count
  (~32k steps at rtol 1e-6), not the rhs. Machine was loaded (load avg 5–7) during timing.
- Tests: 77 → 101 pass (+6 slow reference tests behind `DOO_SLOW=1`).
