# One solution in depth: the ×4 gen-100 point (draft, 2026-12-01)

**Status:** draft for Chris. One parameter set, simulated on the Mac. Every number below comes from runs logged in `docs/HANDOFF.md` (entries 2026-11-30 and 2026-12-01). Raw results are in `results/gen100_indepth_2026-12-01/` and `results/analysis_pipeline_2026-11-30/gen100_x4_guarded/` (gitignored; scripts beside them).

## The point

This is the best point at generation 100 of the first fictive DE run on Wulver (`results/de_2026-11-04/gen_0100.npz`, rank 0; ×4 box, default weights (1, 1, 0.5, 0.5, 5); J = 1.324). It is the best crawler we have: from rest it moves +0.076 L/s forward under AVB and +0.079 L/s backward under AVA (simple-worm, agar drag K = 10, ends held).

| | $G_{syne}$ | $G_{syni}$ | $G_{gap}$ | $I_{AVA}$ | $I_{AVB}$ | $\tau_w$ | $g_w$ |
|---|---|---|---|---|---|---|---|
| default | 0.07 | 0.05 | 0.03 | 3.0 | 2.5 | 400 | 1.03 |
| this point | 0.042 | 0.185 | 0.023 | 3.83 | 4.41 | 1139 | 1.29 |
| × default | 0.60 | 3.7 | 0.78 | 1.28 | 1.76 | 2.8 | 1.26 |

Units: nS, pA, ms. $G_{syni}$ sits near the top of its range (0.20).

Fictive wave from rest: AVB P/A +0.48 (head leads; worm band +1.24 to +1.63), 0.54 Hz. AVA P/A −0.68 (in band −1.43 to −0.71), 0.53 Hz.

## Headline

1. **The rhythm is local and robust.** A single segment cut off from its neighbours oscillates by itself under both commands. It keeps oscillating when any one neuron class is removed, or when any one class loses its recovery variable.
2. **The wave comes from coupling, mainly two "diagonal" gap junctions.** These link VB in one segment to DB in the next, and AS in one segment to VA in the next. The backward wave needs nothing else. The forward wave also needs the descending chemical excitation (onto DD) to keep the segments locked.
3. **Forward is a narrow balance; backward is sturdy.**
   - The forward wave comes from gap junctions pulling the wave head-first against chemical links that, on their own, pull it tail-first.
   - It survives no ±10% change of excitation ($G_{syne}$), forward drive ($I_{AVB}$) or recovery strength ($g_w$).
   - About 1 start in 4 loses lock and crawls the wrong way.
   - The backward crawl survives ±10% of every parameter and gives one pattern from every start.
4. **Direction is not a clean class switch.** Which classes the command drives, and how hard, both decide the direction. AVB's own three targets driven at AVA's strength give a backward wave.
5. **Two things the current score cannot see:**
   - whether the segments are locked to one rhythm;
   - whether the muscle waveform is smooth enough for the body to read the wave the right way. The ×10 even-weight best fails this one: it has a worm-like span but backs up.

## 1. What every cell does (portrait)

![every cell](img/portrait_heatmap.png)

- **AVB:**
  - AS, DA, DB, DD, VD and VB oscillate; VA stays below threshold.
  - Each segment fires in two groups about half a cycle apart: a dorsal group (AS, DB, DD, with DA weak), then a ventral group (VB, VD).
- **AVA:**
  - AS, DA, DD and VA oscillate; VB is silent.
  - DB stays below threshold except in the two head segments; VD is partly active.
- **Both:** each command recruits its own ventral motor neurons (VB forward, VA backward). AS and DD work under both.
- **From any start:** the same classes are active from all 21 starts. The start changes the timing between segments, not which cells fire.
- **Muscles** swing only 5–10 mV. Their dorsal-minus-ventral difference carries the wave to the body.

![head, middle and tail segments](img/portrait_traces.png)

## 2. How much the starting state matters

21 starts per command: rest plus 20 random. Three nudges of rest (±1e-6 mV) give exactly the rest result, so rest is not on a knife-edge here. That is unlike the ×10 even-weight best, whose rest outcome differs between Wulver and the Mac.

![starts](img/starts.png)

| | head-first | tail-first | no clear wave | flagged |
|---|---|---|---|---|
| AVB (rest is head-first) | 12 | 4 | 2 | 3 |
| AVA (rest is tail-first) | 0 | 20 | 0 | 1 |

- **AVB head-first starts:** P/A +0.22 to +0.49, crawling 0 to +0.07 L/s (mostly +0.02 to +0.07).
- **AVB tail-first starts:** faster (0.56–0.67 Hz) and back up at about −0.02 L/s.
- **AVA:** crawling mostly +0.06 to +0.09 L/s.

**The forward "tail-first" runs are not a backward wave.** They are segments slipping: middle and tail segments gain 1–2.3 cycles on the head over 20 s. The scorer measures one phase lag at one frequency, so it reads the slipping as a tail-first wave. Under AVA, the segments stay within about 0.45 cycles of the head in 18 of 20 starts.

## 3. Where the rhythm comes from

All six segments are identical copies. Links between segments join only neighbours:

- **Chemical, excitatory** (there is no inhibition between segments):
  - descending (head to tail): AS→DD, DB→DD, VB→DD;
  - ascending (tail to head): VA→DD, AS→muscle, DA→muscle.
- **Gap junctions:** 7 per neighbouring pair.
  - same-class: DB–DB, DD–DD, VD–VD, VB–VB;
  - offset ("diagonal"): VB(s)–DB(s+1) and AS(s)–VA(s+1) (×2).

With every link between segments cut, every segment oscillates in all 36 cases (6 starts × 6 segments):

- 0.40 Hz under AVB and 0.45 Hz under AVA, against 0.54 and 0.52 Hz in the coupled body;
- still oscillating after removing any one class, or the recovery variable of any one class (frequency 0.35–0.65 Hz; irregular when AS has no recovery variable under AVB).

So the rhythm is a property of every segment, shared across several classes, and coupling speeds it up.

## 4. Where the wave comes from

![rhythm and wave sources](img/sources.png)

| Cut (all segments) | AVB | AVA |
|---|---|---|
| none | +0.48, crawls +0.076 | −0.68, crawls +0.079 |
| all inter-segment links | ≈ 0 (no wave) | ≈ 0 |
| all inter-segment gap junctions | **−0.13 to −0.18 in every start, locked; backs up −0.066** | ≈ 0 |
| all inter-segment chemical links | segments unlock; no net motion | **−0.41 to −0.51, locked; crawls +0.078** |
| gap VB–DB (diagonal) | +0.03 to +0.09 (near-synchronous) | ≈ 0 |
| gap AS–VA (diagonal) | −0.07, backs up −0.047 | ≈ 0; no start locks |
| gap DB–DB | segments unlock | little change |
| gap VB–VB | span ≈ 0 to +0.2 | little change |
| chemical AS→DD (descending) | span +0.06 to +0.53, slower | little change |
| gap VD–VD; ascending links onto muscles | no effect | no effect |

Spans are P/A in cycles (+ = head leads). Crawling speeds are in L/s in the commanded direction, from the rest start.

**Reading:**
- The two diagonal gap junctions join a cell in one segment to a different, roughly antiphase class in the next. That turns the phase offset between classes inside a segment into a lag between segments.
- AVA uses them alone.
- AVB also depends on the descending chemical excitation. Without the gap junctions, that excitation makes a locked tail-first wave. With them, it holds a head-first wave together.

**Not yet explained:** the forward lag piles up in the last two segments (segments 0–3 are nearly synchronous). See section 5.

## 5. What switches the direction

![phase map](img/phase_map.png)

- **Phase map:**
  - AVB: the dorsal group leads in every segment and VB follows about 0.4 cycles later. The head-to-tail lag is about 0.08 cycles over segments 0–3, then about 0.2 per step in segments 4–5.
  - AVA: the lag is spread evenly (about 0.12 cycles per segment, tail leading).
- **Experiment:** the two commands differ only in their input current. AVB drives AS, DB and VB at 4.41 pA; AVA drives AS, DA and VA at 3.83 pA. Blending one input into the other, or editing one driven class at a time (rest plus 5 random starts):

![switch](img/switch.png)

- **Blend:** head-first at the pure AVB input. Tail-first at 10–20% AVA. Head-first in every start from 30% to 70%. Tail-first from 90%. The direction is not one flip in the middle.
- **Edits from AVB:**
  - removing AS or DB reverses the wave;
  - removing VB keeps it head-first in every start, but slow (+0.019);
  - driving VA instead of VB reverses it (−0.038).
- **Edits from AVA:**
  - adding DB makes it head-first in every start (+0.054);
  - AVB's three targets at AVA's 3.83 pA stay tail-first and back up (−0.067).
- **So:** DB and AS set the forward direction, VB mostly sets its speed, and drive strength matters as much as which classes are driven. This matches the earlier drive scan, where AVB crawls forward only at exactly 1× its drive.

## 6. Robustness

### Earlier battery (2026-11-30, rest start, with the rhythm guard)

**Class ablation (crawling speed in the commanded direction, L/s):**

| Removed | AVB | AVA |
|---|---|---|
| VB | +0.025 | +0.024 |
| DD | +0.015 | flagged |
| DB | +0.008 | flagged |
| AS | ≈ 0 | +0.002 |
| DA | **−0.138** | −0.005 |
| VA | −0.043 | +0.008 |
| VD | flagged (alternation lost) | **−0.070** |

**Pacemaker removal (class loses its recovery variable):**
- DB: crawls *faster* forward, +0.115 (shorter wave, 0.78 Hz);
- AS: reverses (−0.149).

**Drive (AVB):** forward only at ×1. Every other step tested backs up.

**Viscosity (water to agar):** speed falls smoothly towards water, 15–30× slower at K = 1.5.

### Parameter sensitivity

Each parameter ×0.5 to ×1.5, one at a time; rest plus 5 random starts.

![sensitivity](img/sensitivity.png)

- **AVB:** ±10% of $G_{syne}$, $I_{AVB}$ or $g_w$ makes the rest start back up (worst −0.099).
  - $G_{gap}$ tolerates ±10%; $G_{syni}$ −10% is fine.
  - Two directions make the forward wave hold from more starts:
    - weaker gap junctions between segments: $G_{gap,inter}$ ×0.5 or ×0.75 gives 5/6 good starts at +0.072 and +0.043;
    - slower recovery: $\tau_w$ ×1.1 to ×1.5 gives 4–5/6 good starts at +0.020 to +0.048.
- **AVA:** every parameter at ±10% keeps a backward crawl (+0.041 to +0.092). Most hold at ±25%.

## 7. The body: what the score misses

- The body reads the muscle signal through only six segments. Any harmonic whose phase step between neighbouring segments exceeds half a cycle appears to travel the wrong way.
- **×10 even-weight best:**
  - its forward wave has a worm-like span (+1.53, about 0.3 cycles per segment) and a strongly lopsided waveform (second harmonic 0.66 of the fundamental);
  - its second harmonic therefore steps about −0.4 cycles per segment, and the body backs up;
  - with its muscle signals replaced by pure sines with the same timing, it crawls forward (+0.073).
- **×4 gen 100:** short steps and a milder waveform (second harmonic 0.32), so every part of its signal pushes forward.

![x10 diagnosis](img/x10_why_it_backs_up.png)

## Proposed pipeline for future solutions (for Chris to decide)

Stage numbers say which order to run them in. Costs are Mac times on 8 cores per point.

| Stage | Test | What it answers | Cost | Proposal |
|---|---|---|---|---|
| 0 | **Locking check** in the score and every test: each segment's phase drift against the head over the window | is it one wave or slipping segments? | free | **add** (threshold to decide) |
| 0 | **Waveform check**: harmonic content and per-segment harmonic phase step | will the body read the wave the right way? | free | **add** |
| 1 | Baseline: both commands, rest plus ≥ 5 random starts, plus 3 nudges of rest; body at each valid start | how start-dependent; is rest on a knife-edge | ~3 min | keep, widen (more starts, body per start) |
| 1 | Portrait: every cell, both commands | which cells carry the rhythm | free (same runs) | add |
| 2 | Isolated segments (all inter-segment links cut), plus each class ablated or without its recovery variable | where the rhythm comes from | ~4 min | add; replaces the whole-network pacemaker test |
| 2 | Link-family cuts between segments (gap and chemical, by family) | where the wave comes from | ~5 min | add |
| 2 | Input blend and target edits | what switches direction | ~6 min | add |
| 3 | Parameter sensitivity ±10/25/50% (gap split into intra and inter) | how wide the solution is; which direction is sturdier | ~20 min | keep; subsumes the drive scan |
| 3 | Whole-network class ablation | biology comparison (ablation experiments) | ~3 min | keep for comparison with data |
| 3 | Viscosity sweep | gait change with medium | ~2 min | keep (cheap); low priority |

Cost per point is about 45 min on the Mac. Stages 0–1 could run on every DE finalist, stages 2–3 on the few we choose to study.

## Decisions for Chris

1. **Locking:** add it to the score and the pipeline? If so, which drift threshold (this draft used 0.5 cycles per 20 s)?
2. **Starts:** score the mean over starts (current), the worst start, or penalise the spread?
3. **Span band and waveform:**
   - keep the worm's 1.24–1.63 for a six-segment model;
   - or lower it (about 1.25 or less keeps the second harmonic under half a cycle per segment);
   - or score the span on the fundamental and add a waveform term.
4. **Next search:** a local search around this point along the sturdier directions ($G_{gap,inter}$ down, $\tau_w$ up) before any new global search?
5. **Which pipeline stages to adopt** (table above).

## Open threads

- Why the forward lag piles up in the last two segments (the chain's tail end has no posterior neighbour; untested).
- Everything here is one point. The pipeline should be run on 2–3 other points (×4 final, the even-weight bests) before generalising.
- Body: rod time unit assumed 1 s; muscle activation is the raw D − V; curvature scaled to a fixed peak.
