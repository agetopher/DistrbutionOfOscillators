# Distribution of Oscillators (DoO) — Project Dictionary

A plain-language reference for the neurobiology, signal-processing, mechanics, and optimization jargon used across our code, figures, and collaborator meetings.

---

## Quick-Look Cheat Sheet (Most Used in Meetings)

| Term | One-line translation |
|---|---|
| **Fictive** | Neural activity alone (no mechanical worm body attached). |
| **AVB / AVA** | Forward (`AVB`) and backward (`AVA`) command inputs. |
| **`D − V`** | Dorsal minus ventral muscle voltage — positive bends the worm dorsally, negative ventrally. |
| **`P/A`** | Total phase lag (in wave cycles) from head (Seg 0) to tail (Seg 5). **Positive = head leads (forward)**; **negative = tail leads (backward)**. |
| **`UI`** | Undulatory Index — how unevenly the phase lag is distributed across the 5 gaps between segments (`0` = perfectly uniform steps). |
| **`H1`, `H2`, `H3`** | The main oscillation (`H1`, fundamental) and its 2× and 3× overtones (`H2`, `H3`) that sharpen or distort the wave shape. |
| **`DC` bias** | A constant upward or downward shift in `D − V` (average ≠ 0), making the worm bend more to one side and crawl in circles. |
| **Aliasing** | When a wave steps > 0.5 cycles between neighboring segments, so 6 discrete segments look like a wave running the *wrong way* (wagon-wheel effect). |
| **`K` (drag ratio)** | How much harder it is to push sideways than slide lengthwise on agar (`K = 10`). This asymmetry is what lets the worm move. |
| **Straightness** | Net straight-line distance ÷ total path length walked (`1.0` = ruler-straight; `~0.0` = crawling in circles). |
| **`J` / `J_c`** | Loss (score) to minimize (`0` = perfect; `1000` = failed a hard gate). `J_c` is the score for one command (`AVB` or `AVA`). |

---

## 1. Biology & Neural Circuit Terms

### Ventral Nerve Cord (VNC) & 6 Segments (`102 cells`)
- **Plain English:** The repeating ladder of motor neurons and body-wall muscles running down the worm's belly.
- **In DoO:** Our model has **6 identical repeating segments** (`s = 0..5`, where **Segment 0 = head** and **Segment 5 = tail**). Each segment has 17 cells (11 neurons + 6 muscles) = **102 cells total**, wired using the *C. elegans* connectome (`data/`). Importantly, **the model has no head or tail motor circuits**—our 6 segments correspond to the middle 70% of the worm (`u = 0.15` to `0.85`).

### Command Interneurons (`AVB` and `AVA`)
- **Plain English:** Master "go forward" and "go backward" switches from the worm's head.
- **In DoO:** We don't simulate them as neurons; we inject constant current into the motor classes they drive (one command per simulation):
  - **`AVB` (forward):** drives `AS`, `DB`, `VB` (canonical default `2.5 pA`).
  - **`AVA` (backward):** drives `AS`, `DA`, `VA` (canonical default `3.0 pA`).

### Motor Neuron Classes (Classes 1–7)
- **Excitatory forward neurons:** `DB` (dorsal) and `VB` (ventral).
- **Excitatory backward neurons:** `DA` (dorsal) and `VA` (ventral).
- **Dorsal-only excitatory:** `AS` (driven by *both* `AVB` and `AVA`).
- **Inhibitory cross-inhibitors:** `DD` (inhibits dorsal muscles) and `VD` (inhibits ventral muscles). These enforce dorsal–ventral alternation—when one side contracts, the opposite side relaxes.

### Passive Muscles (Classes 8–9) & `D − V`
- **Plain English:** Each segment has 3 dorsal (`DM`, class 8) and 3 ventral (`VM`, class 9) muscle cells. "Passive" means they do not generate oscillations on their own—they only follow the neurons' voltage with a fast 10 ms leak time constant (`w = 0`).
- **`D − V` signal:** For metrics (`src/metrics.py`), we sum the 3 dorsal muscle voltages minus the 3 ventral muscle voltages in each segment (`6` signals). For `simple-worm` (`src/body.py`), we use all 18 individual `DM_j − VM_j` pairs placed along `u ∈ [0.15, 0.85]`.

### Fictive Locomotion
- **Plain English:** Neural motor patterns recorded *without* a moving body (like a nervous system in a dish).
- **In DoO:** Running the 102-cell ODE alone gives **fictive** muscle voltages. Feeding those voltages into `simple-worm` tests whether the fictive pattern actually produces **body crawling**. A key lesson of the project: a good fictive score does not automatically guarantee good body crawling.

### Proprioception (`g_B`, `g_A`)
- **Plain English:** Stretch feedback—each segment senses how much its neighbor is bent and adjusts its own motor neurons accordingly.
- **In DoO:** Built into `src/model.py`, but **turned OFF (`g_B = g_A = 0`)** in our current searches so we first test whether the neural circuit can generate waves purely from synaptic/gap wiring.

### Homogeneous vs. Spatially Varying (Heterogeneous) Circuit
- **Homogeneous:** Every segment uses the exact same 7 parameters (same synaptic strengths, recovery kinetics, and command drive everywhere). Our collaborators asked us to push the homogeneous model as far as it can go before adding segment-by-segment variation.

### Ablation / Link Cuts (`Params.ablate`, `gap_weights`)
- **Plain English:** Virtual surgery—clamping a neuron class at rest or zeroing specific connections between segments to test *which* cells/links actually create the rhythm vs. the travelling wave. (In our `×4` solutions, each segment oscillates locally on its own, and **inter-segment gap junctions**—especially `VB–DB`—turn those local rhythms into a travelling wave.)

---

## 2. Neuron & Model Parameters (The 7 Search Knobs)

Our DE optimizer tunes **7 shared parameters** across the network:

| Parameter | Units | Plain-English meaning |
|---|---|---|
| **`G_syne`** | `nS` | Strength of **excitatory chemical synapses** (depolarizes postsynaptic cells toward `E_exc = 0 mV`). |
| **`G_syni`** | `nS` | Strength of **inhibitory chemical synapses** (hyperpolarizes postsynaptic cells toward `E_inh = −100 mV`). |
| **`G_gap`** | `nS` | Strength of **gap junctions** (electrical synapses: direct resistive wires pulling two connected cells' voltages together). In our 7-knob search, `G_gap_intra` (within a segment) and `G_gap_inter` (between neighboring segments) are tied to one value. |
| **`I_AVB`** | `pA` | Strength of the **forward** command current (into `AS, DB, VB`). |
| **`I_AVA`** | `pA` | Strength of the **backward** command current (into `AS, DA, VA`). |
| **`tau_w`** (`τ_w`) | `ms` | **Recovery time constant** — how slowly the neuron's fatigue/recovery current `w` builds up and decays. Larger `tau_w` generally slows the oscillation frequency down toward the worm's `0.25–0.60 Hz`. |
| **`g_w`** | `nS` | **Recovery gain** (formerly `beta`) — how strongly the recovery current `w` pulls a depolarized neuron back down once its voltage crosses threshold `T = −45 mV`. Floored at `≥ 1.0 nS`. |

### Bistable Membrane (`L`, `T`, `H`)
- **Plain English:** Each neuron has a cubic-like voltage curve with a low resting state (`L = −70 mV`), an unstable threshold (`T = −45 mV`), and an upper active plateau (`H = −35 mV`). Without the slow recovery variable `w`, a neuron can snap up to `H` and stay stuck there ("bistable"). With `w`, it jumps up to `H`, fatigues, drops back to `L`, recovers, and repeats—creating a **relaxation oscillation** (which naturally tends to produce sharp, non-sinusoidal pulses!).

### Classification: `rhythm` vs. `silent` vs. `latched`
- **`rhythm`:** Valid oscillation — frequency `≥ 0.05 Hz`, at least 2 full cycles in the 20 s window, and summed `D − V` swing `≥ 15 mV`.
- **`latched`:** Stuck on the upper plateau (some neuron's mean voltage stays above threshold `T = −45 mV`) — no oscillation.
- **`silent`:** Flat / dead near rest (`L = −70 mV`) or tiny sub-threshold wiggle (`< 15 mV`).

### Initial Conditions (`rest` vs. `rand1`, `rand2` — `K = 3` Starts)
- **Exact `rest`:** Every cell starts at exact rest (`V = −70 mV, w = 0`).
- **`rand1`, `rand2`:** Small random voltage perturbations at `t = 0`.
- **Why we test `K = 3` starts:** Nonlinear circuits can have multiple coexisting behaviors (e.g., crawling forward from rest, but getting stuck or reversing from a slightly perturbed start). Scoring across 3 starts rewards circuits that settle into the **same** wave regardless of starting state.

### BDF Solver (`src/simulate.py`)
- **Plain English:** Backward Differentiation Formula—a stiff ODE integrator in SciPy used because neurons jump sharply between `L` and `H` (fast voltage, slow recovery). Canonical run = **30 s** total, discarding the first 10 s transient and scoring the **last 20 s**.

---

## 3. Wave, Phase & Signal-Processing Metrics

### Phasor (`X`)
- **Plain English:** A single complex number capturing both the **amplitude** (`|X|`) and **timing/phase** (`arg X`) of the best-fitting sine wave at frequency `f`.
- **Why it's useful:** Comparing phasors of two segments (`angle(X_k · conj(X_{k+1})) / 2π`) directly tells you what fraction of a cycle segment `k + 1` lags behind segment `k`.

### Phase Step (`Δφ_k`) & Phase Span (`P/A` or `pa_cycles`)
- **Phase step (`phase_step_1..5`):** How much segment `k + 1` lags behind segment `k`, measured in **cycles** (`1.0 cycle = 360°`, `0.5 cycle = antiphase / 180°`). Each step is wrapped to `(-0.5, +0.5]`.
- **`P/A` (Posterior-to-Anterior phase span):** Sum of all 5 adjacent steps from Segment 0 (head) to Segment 5 (tail):
  - **Positive `P/A` (`+`)** = head leads, wave travels **head → tail** (**forward crawling**).
  - **Negative `P/A` (`−`)** = tail leads, wave travels **tail → head** (**backward crawling**).
  - **`P/A ≈ 0`** = all segments move together (a **standing wave** → zero forward motion).
- **Example:** `P/A = +0.75` means the 6 segments span three-quarters of one complete wave, with each segment trailing the one in front of it by `+0.15` cycles (`5 × 0.15 = 0.75`).

### `R²` (`linearity_r2`)
- **Plain English:** How closely the cumulative phase lag vs. segment number falls on a straight line (`1.0` = perfectly constant wave speed down the body).
- **Caveat:** A wave with one wrong-sign step or a big jump can still get a deceptively high `R²` (`0.85–0.92`), which is why `UI` and direct step checks matter too.

### `UI` (Undulatory Index)
- **Plain English:** Measures how *uneven* the 5 inter-segment phase steps are, independent of total span.
- **Exact formula:** Normalize each step by the total span (`n_k = step_k / sum(steps)`), then take the standard deviation of those 5 fractions.
  - Perfect uniform wave (`[0.15, 0.15, 0.15, 0.15, 0.15]`): all `n_k = 0.20` → **`UI = 0.000`**.
  - Gentle taper (`[0.07, 0.11, 0.15, 0.19, 0.23]`): **`UI = 0.075`** (still crawls at 88% speed!).
  - Big tail jump (`[0.04, 0.04, 0.04, 0.23, 0.40]`, like `Phase 2 ×4`): **`UI = 0.193`** (cuts speed 4×!).
- **Why it broke in the old loss (`ui_gate = "in_band"`):** The old scorer turned `UI` completely **OFF (`0.0`)** whenever `P/A` was outside `[1.24, 1.63]`, so `Phase 2 ×4` paid zero `UI` penalty for dumping `+0.395` cycles onto its last step!

### D–V Antiphase Deviation (`mean_abs_dv_phase_dev`)
- **Plain English:** Checks whether dorsal and ventral muscles in the same segment alternate properly (`0.5` cycles = exact opposite phase). `0.00` = perfect alternation; `0.50` = moving in lockstep (useless for bending).

### Fundamental (`H1`) & Harmonics (`H2`, `H3`)
- **Plain English:** Any repeating wave of frequency `f` can be decomposed into a pure sine at `f` (**fundamental `H1`**) plus faster sine waves at `2f` (**2nd harmonic `H2`**), `3f` (**3rd harmonic `H3`**), etc.
- **Why they differ dramatically in `simple-worm`:**
  - **Odd harmonics (`H3`, e.g., a symmetric square-like wave):** Keep dorsal and ventral halves symmetric—crawl fast and straight at `P/A = 0.75`!
  - **Even harmonics (`H2`, specifically `cos 2θ` in phase with `H1`):** Make one peak sharp/deep and the opposite trough broad/shallow—breaking dorsal–ventral symmetry and **curling the worm into tight circles even when DC = 0**!
  - **Sawtooth (`sin 2θ`):** Tilts rise vs. fall speed while keeping dorsal and ventral peak heights equal—still crawls mostly straight (`str = 0.89`).

### `DC` Bias / Offset (`dc/H1`)
- **Plain English:** The time-average of `D − V` divided by the oscillation amplitude `H1`. If `DC > 0`, the worm spends more integrated curvature bent dorsally than ventrally—just like locking a car's steering wheel slightly to the left. Even **`dc/H1 = 0.10`** curls `simple-worm` into circles.

### Peak Asymmetry (`pk_asym`)
- **Plain English:** `(|max dorsal bend| − |max ventral bend|) / (|max dorsal| + |max ventral|)`. `0` means equal dorsal and ventral peak bends (straight crawling); nonzero means deeper bends to one side (turning/circling).

### Nyquist Limit & Spatial Aliasing (The Wagon-Wheel Effect)
- **Plain English:** Just like car wheels on film can appear to spin backwards when the frame rate is too slow, a travelling wave sampled at only **6 discrete segments** cannot unambiguously represent a step larger than `0.5` cycles/segment:
  - A step of `+0.60` cycles looks identical to `−0.40` cycles (running **backwards**!).
  - Worse: if the fundamental `H1` steps by `+0.29` cycles/segment (`P/A = +1.46`), then its **2nd harmonic `H2`** steps by `2 × 0.29 = +0.58 ≡ −0.42` cycles/segment, and its **3rd harmonic `H3`** steps by `3 × 0.29 = +0.87 ≡ −0.13` cycles/segment—**both harmonics run backwards** and can overpower `H1` to push the worm in reverse!
  - Keeping `P/A < 1.25` (step `< 0.25`) guarantees `H2` travels in the *same* direction as `H1`.

### `cycle_cv`
- **Plain English:** Coefficient of variation (standard deviation ÷ mean) of the time between successive wave peaks. `0.00` = metronome-steady period; `> 0.15` = irregular / jittery rhythm.

### Kymogram (Space–Time Heatmap)
- **Plain English:** A 2D picture of the entire worm's bending over time: **vertical axis = body position** (head at top `u = 0`, tail at bottom `u = 1`), **horizontal axis = time (s)**, **color = curvature** (red = dorsal bend, blue = ventral bend).
- **How to read it in 1 second:**
  - **Diagonal stripes sloping down-right (`\`)** = head leads → **forward wave**.
  - **Diagonal stripes sloping up-right (`/`)** = tail leads → **backward wave**.
  - **Vertical stripes (`|`)** = standing wave / locked (zero motion).
  - **Mostly one color (solid red or blue)** = huge DC bias (curling in circles).

---

## 4. Stability Metrics & Failure Flags (The Gatekeepers)

### Limit Cycle vs. Drifting / Transient / Bursting
- **Limit cycle:** A true steady-state oscillation—once reached, every cycle repeats identically forever (`phase_drift ≈ 0`, `amp_drift ≈ 0`, works at 30 s and 90 s alike).
- **Drifting / slipping:** Segments oscillate at slightly different frequencies, so their relative phase slowly wanders over time (looks like a wave for 10 s, then falls apart at 40–90 s—what happened in `Phase 1 ×4`).
- **Bursting:** Long silent pauses punctuated by brief bursts of spikes (what `Phase 1 ×10` did to cheat the FFT frequency score).

### `phase_drift_cycles`, `amp_drift_frac`, & `drift_flag` (Added in Phase 2)
- **How it works (`Hann-WLS`):** We slide a 4 s sub-window across the 20 s analysis window (every 0.5 s) and fit `[1, cos(2πft), sin(2πft)]` with Hann-weighted least squares (**Hann-WLS** avoids false drift from short-window leakage).
- **`phase_drift_cycles`:** The largest wander (max − min, in cycles) of any segment's phase relative to Segment 0 across all sub-windows. `0.005` = rock-solid limit cycle; `> 0.50` triggers **`drift_flag`** (hard fail).
- **`amp_drift_frac`:** How much oscillation amplitude grows or shrinks between the first half and second half of the window (`|A₂ − A₁| / mean(A)`). Catches dying or growing transients.

### The Other Hard Failure Flags (Any True → `J_c = 1000`)
- **`unwrap_flag`:** Some adjacent segment step exceeded `unwrap_limit = 0.40` cycles—too close to the `0.50` Nyquist ambiguity boundary to trust the wave direction.
- **`harmonic_flag`:** `D − V` oscillates at `2×` the single-side (`D` or `V`) frequency—a signature that dorsal and ventral lost alternation and are beating in phase.
- **`alternation_flag`:** More than half of the segments lost dorsal–ventral antiphase (`|phase − 0.5| > 0.25`).
- **`too_few_cycles`:** Fewer than 2 full wave cycles in the 20 s window (too slow to measure reliably).

### 90 s `duration` Check (`analyze_solution.py`)
- **Plain English:** DE only simulates 30 s (fast enough for thousands of runs). To make sure winners don't fall apart later, we test finalists for **90 s** and check 4 windows (`10–30 s`, `40–60 s`, `70–90 s`, and full `10–90 s`) across all 3 starts.

---

## 5. Body Mechanics & `simple-worm` Terms

### `simple-worm` (Ranner 2020)
- **Plain English:** A finite-element physics simulator (built on FEniCS) that models *C. elegans* as a continuous 95-point **inextensible, zero-inertia elastic rod** (length `L = 1`) crawling on a resistive surface.

### Overdamped / Stokes Flow (Zero Inertia)
- **Plain English:** At millimeter worm scale in viscous fluid or agar, drag completely overwhelms mass (`m·a ≈ 0`). The instant the worm stops bending, it stops moving—there is zero coasting or momentum.

### Anisotropic Drag & Drag Ratio `K`
- **Plain English:** Drag is different in different directions: sliding lengthwise along the body has drag `1`, while pushing sideways perpendicular to the body has drag `K`.
  - **Agar (`K = 10`, our default):** 10× harder to push sideways than slide forward. This anisotropy is the *only* reason undulation creates forward thrust.
  - **Water (`K = 1.5`):** Nearly equal drag in all directions → worm slips wildly and speed drops 15–30×.

### Scallop Theorem
- **Plain English:** A classic theorem of zero-inertia physics (Purcell 1977): any time-reversible body motion—such as a **standing wave** (`P/A = 0`, where the whole body bends left then right synchronously)—produces **exactly zero net displacement**. You *must* break time-reversal symmetry with a travelling wave (`P/A ≠ 0`) to move.

### Bending Stiffness `A` & Internal Viscosity `B`
- **Plain English:** Inside `simple-worm`, the bending moment is `y = A(κ − α_pref) + B·dκ/dt`. With our defaults **`A = 1, B = 0`**, there is zero internal damping, so the rod's **realized curvature `κ(u, t)`** snaps almost instantaneously to match our **prescribed muscle curvature `α_pref(u, t)`** (`r = +0.999`). The rod does not smooth out neural defects.

### Missing Head & Tail (`0.583 L` vs. `0.70 L`) & `ends="held"` vs. `ends="zero"`
- Our 18 muscles span `u ∈ [0.15, 0.85]` (`0.70 L`), and the center of Segment 0 (`u = 0.208`) to Segment 5 (`u = 0.792`) is only **`0.583 L`**.
- The unmodelled head (`0–0.15`) and tail (`0.85–1.00`) tips must be given *some* curvature:
  - **`ends="held"` (default):** Extends the first/last muscle's curvature flat out to the tip (head and tail keep bending).
  - **`ends="zero"` (checked alongside):** Sets unmodelled tips straight (`α = 0`).
- **Why this changes `P/A`:** Real worm tracking (Anwar 2023) measures `1.24–1.63` cycles over a **full `1.0 L` worm**. Scaling that wavelength to our `0.583 L` segment span gives **`+0.72 to +0.95` cycles**—which is exactly where `simple-worm` hits peak speed (`+0.218 L/s`)!

### Fixed Peak Curvature (`6.3 L⁻¹`) & Tilt Angle `θ_max`
- In `src/body.py`, we normalize peak curvature `|α|` to `6.3 L⁻¹` (from Shen 2011). Because body tilt angle is the spatial integral of curvature, `θ_max ≈ 6.3 / (2π · N_waves)`: packing too many waves onto the body (`P/A = 1.45` → `2.5 waves/body`) shrinks the bend angle into tiny shallow ripples, cutting thrust 4×.

### Directed Speed (`L/s`), Arc Speed, & Straightness
- **Directed speed (`L/s`):** Net displacement *along the commanded direction* (head-first for `AVB`, tail-first for `AVA`) divided by `20 s`. Positive = right way; negative = **backing up / reversed**. Real *C. elegans* crawls at `~0.26 L/s`.
- **Arc speed (`L/s`):** Total distance moved along the curved path ÷ `20 s`. A circling worm can have high arc speed (`0.21 L/s`) but near-zero directed speed (`0.00 L/s`).
- **Straightness:** `|net displacement| / total path length` (`0` to `1`). `> 0.85` = straight crawling; `< 0.20` = tight circling or wandering.

### Muscle Calcium Low-Pass Filter (Open Design Option)
- **Plain English:** Real *C. elegans* muscle force doesn't track membrane voltage instantaneously—calcium influx/decay acts like a sluggish low-pass filter (`τ ≈ 0.1–0.5 s`) that smooths sharp spikes (`H2`, `H3`) before they bend the cuticle. Whether to add this to `body.py` vs. keep `body.py` raw and require clean waveforms in the neural circuit is an open question for today's meeting.

---

## 6. Optimization & Loss-Function Terms

### Differential Evolution (`DE`, `run_de.py`)
- **Plain English:** A population-based, derivative-free global optimizer. Each **generation (`gen`)**, it maintains a pool of `pop` candidate parameter sets (e.g., `20` or `40`), creates mutated/recombined trials by adding scaled differences between population members, simulates each trial, and keeps whichever has the lower loss `J`.

### Search Box (`×4` vs. `×10`)
- How far each of the 7 parameters can move from its published default (in log scale):
  - **`×4` box:** `default ÷ 4` to `default × 4` (`pop = 20`).
  - **`×10` box:** `default ÷ 10` to `default × 10` (`pop = 40`). Contains `×4`, so it *can* find better solutions—but also contains more wild/bistable corners where a flawed loss function can be "cheated."

### Convergence (`tol`, `std/mean`)
- **Plain English:** When all `pop` candidates have clustered into the same valley so their scores barely differ (`std(J) / mean(J) < tol = 0.01`) and `best J` stops dropping.

### Loss / Objective (`J`, `J_c`) & Hinge (Band-Distance) Loss
- **`J_c`:** The loss for one command (`AVB` or `AVA`) on one run—a weighted sum of error terms (`0` = inside every target band).
- **Hinge / band-distance loss:** Zero penalty anywhere inside an acceptable interval `[lo, hi]`, and linear penalty outside it (`lo − x` if too low, `x − hi` if too high).

### Additive vs. Bottleneck Aggregation (`max + 0.5 min`)
- **Old (Additive):** `J = J_AVB + J_AVA`. Problem: DE can slash `J_AVB` from `0.60 → 0.09` while leaving `J_AVA` stuck at `0.63` (carrying 87% of `J`).
- **Proposed (Bottleneck):** `J = max(J_AVB, J_AVA) + 0.5 · min(J_AVB, J_AVA)`. Always puts primary gradient pressure on whichever direction (`AVB` or `AVA`) is currently worse, while still rewarding improvements to the better one.

### "Cheating" the Loss / Local Minimum
- **Plain English:** Optimizers are ruthless literalists—if a metric has a loophole, DE *will* exploit it. Two examples we caught:
  1. `Phase 1 ×10` fired slow bursts every `7.3 s` (`0.137 Hz`) whose **3rd harmonic** landed at `0.41 Hz`, fooling the FFT frequency check into passing a bursting circuit.
  2. `Phase 2 ×4` put `0.04` cycles on segments 0–4 and dumped `+0.395` cycles on the last gap (right under `unwrap_limit = 0.40`), paying `UI = 0` because `UI` was gated off outside `[1.24, 1.63]`.

### Wulver
- NJIT's HPC cluster (Slurm) where we run 40-core DE jobs (`~50 s/gen` for `pop = 20`, `~100 s/gen` for `pop = 40`) using the portable conda environment `doo`.
