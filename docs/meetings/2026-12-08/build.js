const path = require("path");
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.argv[2]);

const HERE = __dirname;
const IMG = (f) => path.join(HERE, "img", f);
const OUT = path.join(HERE, "2026-12-08_loss_redesign.pptx");

const THEME = {
  name: "DoO Agar",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "1A1A1A",
    lt1: "FFFFFF",
    dk2: "16323F",
    lt2: "EEF3F2",
    accent1: "1B7A8C",
    accent2: "D9822B",
    accent3: "6B8F71",
    accent4: "8A9BA8",
    accent5: "B5473A",
    accent6: "C9D6D3",
    hlink: "1B7A8C",
    folHlink: "6B8F71",
  },
};

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "DoO: Post-12/01 Update & Ground-Up Loss Redesign";
const C = pres.SchemeColor;
const W = 13.333;
const M = 0.6;
const CW = W - 2 * M; // 12.133

pres.defineSlideMaster({
  title: "DARK",
  background: { color: C.text2 },
  objects: [
    {
      placeholder: {
        options: {
          name: "title",
          type: "title",
          x: M,
          y: 2.0,
          w: CW,
          h: 2.0,
          fontSize: 40,
          bold: true,
          color: C.background1,
          valign: "bottom",
          align: "left",
        },
        text: "",
      },
    },
    {
      placeholder: {
        options: {
          name: "body",
          type: "body",
          x: M,
          y: 4.2,
          w: CW,
          h: 1.5,
          fontSize: 18,
          color: C.accent6,
          valign: "top",
        },
        text: "",
      },
    },
  ],
});

pres.defineSlideMaster({
  title: "LIGHT",
  background: { color: C.background1 },
  objects: [
    {
      placeholder: {
        options: {
          name: "title",
          type: "title",
          x: M,
          y: 0.35,
          w: CW,
          h: 0.85,
          fontSize: 28,
          bold: true,
          color: C.text2,
          valign: "middle",
          align: "left",
        },
        text: "",
      },
    },
    {
      text: {
        text: "DoO · post-12/01 update & loss redesign · 8 Dec 2026",
        options: { x: M, y: 7.05, w: 7, h: 0.28, fontSize: 10, color: C.accent4, margin: 0 },
      },
    },
  ],
  slideNumber: { x: W - M - 0.6, y: 7.05, w: 0.6, h: 0.28, fontSize: 10, color: C.accent4, align: "right" },
});

const T = (s, text, o) => s.addText(text, { isTextBox: true, fontSize: 14, color: C.text1, valign: "top", ...o });
const card = (s, x, y, w, h, name, fill = C.background2, border = C.background2) =>
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, {
    x,
    y,
    w,
    h,
    rectRadius: 0.1,
    fill: { color: fill },
    line: { color: border, pt: border === fill ? 0 : 1 },
    objectName: name,
  });

const dot = (s, x, y, label, col, name) => {
  s.addShape(pres.shapes.OVAL, {
    x,
    y,
    w: 0.46,
    h: 0.46,
    fill: { color: col },
    line: { color: col },
    objectName: name,
  });
  T(s, String(label), {
    x,
    y,
    w: 0.46,
    h: 0.46,
    fontSize: 15,
    bold: true,
    color: C.background1,
    align: "center",
    valign: "middle",
    margin: 0,
  });
};

const fit = (sl, f, px, x, y, w, h, alt, name) => {
  const r = Math.min(w / px[0], h / px[1]);
  const iw = px[0] * r;
  const ih = px[1] * r;
  sl.addImage({
    path: IMG(f),
    x: x + (w - iw) / 2,
    y: y + (h - ih) / 2,
    w: iw,
    h: ih,
    altText: alt,
    objectName: name,
  });
};

const cards2x2 = (sl, items, top, rowH, labelFn, dotCol = C.accent1) =>
  items.forEach(([h, d], i) => {
    const x = M + (i % 2) * 6.18;
    const y = top + Math.floor(i / 2) * rowH;
    const w = 5.95;
    card(sl, x, y, w, rowH - 0.22, `card ${i + 1}`);
    dot(sl, x + 0.25, y + 0.25, labelFn ? labelFn(i) : i + 1, dotCol, `dot ${i + 1}`);
    T(sl, h, {
      x: x + 0.88,
      y: y + 0.24,
      w: w - 1.1,
      h: 0.48,
      fontSize: 17,
      bold: true,
      color: C.text2,
      margin: 0,
      valign: "middle",
    });
    T(sl, d, {
      x: x + 0.88,
      y: y + 0.78,
      w: w - 1.1,
      h: rowH - 1.08,
      fontSize: 14,
      margin: 0,
    });
  });

const styledTable = (sl, rows, opts) => {
  const { highlightRows = [], fontSize = 13, rowH = 0.46, ...rest } = opts;
  sl.addTable(
    rows.map((r, i) =>
      r.map((c, j) => ({
        text: c,
        options: {
          bold: i === 0 || j === 0,
          color: i === 0 ? C.background1 : C.text1,
          fill: {
            color:
              i === 0
                ? C.text2
                : highlightRows.includes(i)
                ? C.background2
                : i % 2 === 0
                ? "F8FAFA"
                : C.background1,
          },
          align: j === 0 ? "left" : "center",
        },
      }))
    ),
    {
      fontSize,
      rowH,
      margin: [0.04, 0.08, 0.04, 0.08],
      valign: "middle",
      border: { type: "solid", color: C.accent6, pt: 0.8 },
      ...rest,
    }
  );
};

let s;

// ============================================================================
// SLIDE 1 — Title (DARK)
// ============================================================================
s = pres.addSlide({ masterName: "DARK" });
s.addText("Post-12/01 Update &\nDesigning the Loss from First Principles", { placeholder: "title" });
s.addText(
  "Converged runs, steady-state scoring, simple-worm wave physics, and our Wednesday Wulver plan\nDistribution of Oscillators · 8 December 2026",
  { placeholder: "body" }
);
s.addNotes(
  "GOAL OF TODAY'S TALK:\n" +
  "• Walk through everything we ran since last Tuesday (12/01): converging the old runs, adding steady-state scoring, and generating body kymograms.\n" +
  "• Show clearly why continuing the old loss alone isn't enough — and what 61 controlled simple-worm wave experiments taught us about what the body actually needs.\n" +
  "• End by aligning on 4 concrete choices for a ground-up loss function so we can launch fresh Wulver runs tomorrow (Wednesday, after today's maintenance)."
);

// ============================================================================
// SLIDE 2 — Recap of 12/01 goals & what we completed
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Since 12/01: all four collaborator goals completed", { placeholder: "title" });
T(
  s,
  "We stayed strictly homogeneous (7 shared parameters, no spatial variation yet) and completed the convergence, stability, body-kymogram, and physics diagnostics before redesigning the loss.",
  { x: M, y: 1.25, w: CW, h: 0.65, fontSize: 16, margin: 0 }
);
cards2x2(
  s,
  [
    [
      "1. Converged Phase 1 searches",
      "Resumed default-weight ×4 to gen 900 (best forward crawl: +0.083 L/s at 70–90 s) and ×10 to convergence at gen 731 (exposed a bursting local minimum).",
    ],
    [
      "2. Steady-state metric + 90 s test",
      "Added Hann-WLS phase drift, midpoint amplitude drift, and drift_flag to DE; added a 90 s duration test. Phase 2 steady-state runs achieved 0/48 failures over 90 s.",
    ],
    [
      "3. simple-worm body kymograms",
      "Captured realized rod curvature κ(u, t) alongside prescribed muscle input α(u, t). Confirmed the rod tracks muscle input faithfully (r = +0.999, B = 0).",
    ],
    [
      "4. First-principles wave physics",
      "Ran 61 controlled 6-segment synthetic waves in simple-worm to measure directly what span, frequency, uniformity, symmetry, and amplitude make the rod crawl.",
    ],
  ],
  2.05,
  2.35,
  (i) => i + 1,
  C.accent1
);
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Quick checklist against what we agreed on 12/01: all 4 items are done, and we kept the circuit strictly homogeneous (7 shared parameters across all 6 segments).\n" +
  "• 1) Resumed last week's ×4 and ×10 runs to convergence.\n" +
  "• 2) Built and tested a steady-state drift metric + 90 s stability test, then ran Phase 2 steady-state DE.\n" +
  "• 3) Built realized body curvature kymograms from simple-worm (realized κ tracks prescribed α at r = +0.999).\n" +
  "• 4) When Phase 2 exposed a surprising paradox, we stepped back and ran 61 controlled synthetic wave tests in simple-worm to design the next loss from first principles.\n" +
  "TRANSITION: Let's start with what happened when we continued last week's runs."
);

// ============================================================================
// SLIDE 3 — Phase 1 continued to convergence (AVB | AVA kymograms per run)
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Phase 1 continued to convergence: ×4 finds both waves; ×10 locks into bursting", { placeholder: "title" });
fit(s, "p1_convergence.png", [1575, 600], M, 1.2, CW, 2.75, "Phase 1 DE convergence curves for x4 and x10", "p1 conv");
fit(s, "p1_x4_avb_ava.png", [1496, 552], M, 4.08, 5.95, 2.38, "Phase 1 x4 gen 900 AVB and AVA realized body curvature kymograms", "p1 x4 kymo");
fit(s, "p1_x10_avb_ava.png", [1496, 552], M + 6.18, 4.08, 5.95, 2.38, "Phase 1 x10 gen 731 AVB and AVA realized body curvature kymograms", "p1 x10 kymo");
T(s, "×4 gen 900: head→tail (AVB, +0.059) & tail→head (AVA, −0.065) — right ways, but both drift", {
  x: M,
  y: 6.52,
  w: 5.95,
  h: 0.42,
  fontSize: 11.2,
  bold: true,
  color: C.accent1,
  align: "center",
  margin: 0,
});
T(s, "×10 gen 731: AVB fires 3 vertical bursts (backs up −0.018); AVA is irregular and stalls (−0.006)", {
  x: M + 6.18,
  y: 6.52,
  w: 5.95,
  h: 0.42,
  fontSize: 11.2,
  bold: true,
  color: C.accent5,
  align: "center",
  margin: 0,
});
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Top: convergence of last week's two default-weight runs — ×4 ran gen 300 → 900 (J dropped 1.04 → 0.75); ×10 ran gen 200 → 731 and hit tol = 0.01 (J dropped 1.77 → 1.48).\n" +
  "• Bottom-left (×4 gen 900, AVB | AVA realized rod curvature κ; tracks prescribed α at r = +0.999): stripes slope down-right under AVB (+0.73, crawls +0.059 forward) and up-right under AVA (−0.64, crawls −0.065 backward) — sign convention throughout: + = forward (head-first), − = backward (tail-first), matching P/A.\n" +
  "• Bottom-right (×10 gen 731, AVB | AVA): even though ×4 ⊂ ×10, the wider box converged into a slow-bursting local minimum — AVB fires just 3 vertical bursts in 20 s (0.14 Hz scored via its 3rd harmonic 0.41 Hz!) and backs up (−0.018), while AVA is jagged and stalls (−0.006 L/s).\n" +
  "TRANSITION: Now let's compare last week's early checkpoints directly against these continued runs."
);

// ============================================================================
// SLIDE 4 — NEW: Last Week vs. Continued Runs (Weakness of the Old Loss)
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Last week vs. continued runs: lower old J did not buy crawling or stability", { placeholder: "title" });
styledTable(
  s,
  [
    ["Run (old default loss)", "Checkpoint", "Score J", "AVB P/A", "AVB v (str)", "AVA P/A", "AVA v (str)", "Drift (AVB / AVA)"],
    ["×4 box (last week)", "gen 100", "1.324", "+0.48", "+0.076 (0.59)", "−0.68", "−0.079 (0.71)", "0.47 / 0.28"],
    ["×4 box (last week)", "gen 300", "1.042 (−21%)", "+0.51", "+0.025 (0.33)", "−0.66", "−0.045 (0.71)", "0.84* / 0.46"],
    ["×4 box (continued)", "gen 900", "0.746 (−44%)", "+0.73", "+0.059 (0.60)†", "−0.64", "−0.065 (0.68)", "0.69* / 0.64*"],
    ["×10 box (last week)", "gen 200", "1.770", "−0.09", "−0.006 (0.16)", "−0.66", "−0.015 (0.09)", "0.14 / 0.52*"],
    ["×10 box (continued)", "gen 731 (conv.)", "1.480 (−16%)", "−0.06", "−0.018 (0.34)", "−0.70", "−0.006 (0.06)", "NaN / 0.55*"],
  ],
  {
    x: M,
    y: 1.28,
    w: CW,
    colW: [2.15, 1.45, 1.38, 0.9, 1.62, 0.9, 1.62, 2.11],
    fontSize: 12.2,
    rowH: 0.54,
    highlightRows: [1, 3, 5],
  }
);

card(s, M, 4.72, 5.95, 2.08, "old vs new x4", C.background2, C.accent2);
T(s, "×4 continued (gen 100 → 300 → 900)", {
  x: M + 0.22,
  y: 4.84,
  w: 5.5,
  h: 0.36,
  fontSize: 15.5,
  bold: true,
  color: C.accent2,
  margin: 0,
});
T(
  s,
  "• Cutting J by 44% (1.324 → 0.746) actually made 10–30 s crawling SLOWER than gen 100 and made phase drift WORSE (0.47/0.28 → 0.69/0.64).\n• †Late 70–90 s AVB reaches +0.083 L/s (our best forward crawl yet), but AVA fails unwrap_flag on all 3 starts after 30 s.",
  { x: M + 0.22, y: 5.25, w: 5.5, h: 1.45, fontSize: 13, margin: 0 }
);

card(s, M + 6.18, 4.72, 5.95, 2.08, "old vs new x10", C.background2, C.accent5);
T(s, "×10 continued (gen 200 → 731, converged)", {
  x: M + 6.4,
  y: 4.84,
  w: 5.5,
  h: 0.36,
  fontSize: 15.5,
  bold: true,
  color: C.accent5,
  margin: 0,
});
T(
  s,
  "• Running 531 extra generations shaved 0.29 off J by polishing the SAME slow-bursting cheat — pushing AVB further backwards (−0.006 → −0.018 L/s) and AVA to −0.006 L/s (reverses forward to +0.026 at 70–90 s).\n• Proof that more compute alone cannot overcome a leaky loss function.",
  { x: M + 6.4, y: 5.25, w: 5.5, h: 1.45, fontSize: 13, margin: 0 }
);
T(s, "10–30 s rest start, K = 10 held. Sign: + = forward (head-first), − = backward (tail-first), matching P/A. *Exceeds drift_limit (0.50); NaN = silent gaps.", {
  x: M,
  y: 6.82,
  w: CW,
  h: 0.22,
  fontSize: 10,
  color: C.accent4,
  margin: 0,
});
s.addNotes(
  "KEY MESSAGE:\n" +
  "• This is the cleanest proof that the old loss function was misaligned with real crawling.\n" +
  "• Look at ×4: gen 100 (last week) had J = 1.324 and crawled +0.076 forward / −0.079 backward (both right way!). Continuing to gen 300 cut J by 21%, yet crawling dropped 2–3×! Continuing all the way to gen 900 cut J by 44% (to 0.746): 10–30 s crawling was STILL slower than gen 100 (+0.059 / −0.065), and phase drift got WORSE on both commands (AVA breaks completely after 30 s on all 3 starts).\n" +
  "• Look at ×10: continuing 531 extra generations to full convergence (gen 200 → 731) lowered J from 1.77 → 1.48, yet AVB went from −0.006 to −0.018 L/s (faster backwards!) and AVA stalled at −0.006 L/s (reversing forward to +0.026 at 70–90 s).\n" +
  "• Note the stars (*) in the last column: our new Phase 2 drift check flags ALL of those converged solutions automatically.\n" +
  "TRANSITION: So what happened when we turned on the steady-state drift metric in Phase 2?"
);

// ============================================================================
// SLIDE 5 — Phase 2 steady-state DE: 0/48 failures over 90 s!
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Phase 2 steady-state DE completely solved 90-second stability (0/48 failures)", { placeholder: "title" });
fit(s, "p2_convergence.png", [1575, 600], M, 1.3, 7.2, 2.75, "Phase 2 steady-state DE convergence", "p2 conv");

card(s, M, 4.2, 7.2, 2.55, "p2 summary card");
T(s, "What the steady-state term achieved (300 gens)", {
  x: M + 0.25,
  y: 4.35,
  w: 6.7,
  h: 0.4,
  fontSize: 16,
  bold: true,
  color: C.text2,
  margin: 0,
});
T(
  s,
  [
    { text: "• Zero drift failures across all 48 windows (90 s × 3 starts × 2 commands) in both ×4 and ×10.\n", options: { bullet: false } },
    { text: "• ×10 escaped Phase 1's bursting dead end at gen ~155, dropping J from 1.99 → 0.731 (40/40 finite).\n" },
    { text: "• ×10 AVB hit a clockwork 90 s limit cycle matching EVERY worm target: P/A = +1.46, R² = 0.99999, UI = 0.0013, phase drift = 0.005 cyc over 80 s.\n" },
    { text: "• Yet neither Phase 2 finalist crawls in the right direction on raw muscle output — exposing flaws in the remaining loss terms.", options: { bold: true, color: C.accent5 } },
  ],
  { x: M + 0.25, y: 4.82, w: 6.7, h: 1.85, fontSize: 13.2, margin: 0 }
);

fit(s, "p2_x10_duration.png", [1020, 1260], 8.05, 1.25, 4.65, 5.5, "90-second duration check of Phase 2 x10 steady best", "p2 dur");
T(s, "×10 steady gen 300: 90 s duration test (3 starts × 2 commands)", {
  x: 8.05,
  y: 6.72,
  w: 4.65,
  h: 0.28,
  fontSize: 10.5,
  color: C.accent4,
  align: "center",
  margin: 0,
});
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Adding the steady-state metric (phase_drift + amp_drift + drift_flag ≤ 0.50) was a massive success for stability.\n" +
  "• Point to the right plot (90 s duration test of ×10 steady): flat lines across 10–30 s, 40–60 s, 70–90 s, and 10–90 s across ALL 3 starting states! Zero failures out of 48 windows across both ×4 and ×10.\n" +
  "• Even better, rejecting bursting let ×10 break out of Phase 1's dead end around gen 155 and drop J to 0.731.\n" +
  "• ×10 AVB hit EVERY single fictive worm target simultaneously: P/A = +1.46, R² = 0.99999, UI = 0.0013, drift = 0.005 cycles over 80 seconds!\n" +
  "• Punchline: And yet when we put it into simple-worm, it crawled BACKWARDS. Let's look at its kymograms."
);

// ============================================================================
// SLIDE 6 — Phase 2 steady-state body kymograms (both runs, AVB | AVA)
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Phase 2 kymograms: steady waves, yet both runs fail in simple-worm", { placeholder: "title" });
fit(s, "p2_x10_avb_ava.png", [1496, 552], M, 1.22, 8.15, 2.78, "Phase 2 x10 steady AVB and AVA realized body curvature kymograms", "p2 x10 kymo");
fit(s, "p2_x4_avb_ava.png", [1496, 552], M, 4.08, 8.15, 2.78, "Phase 2 x4 steady AVB and AVA realized body curvature kymograms", "p2 x4 kymo");

card(s, 8.92, 1.26, 3.81, 2.7, "x10 callout", C.background2, C.accent5);
T(s, "×10 steady (J = 0.731)", {
  x: 9.1,
  y: 1.36,
  w: 3.45,
  h: 0.34,
  fontSize: 15,
  bold: true,
  color: C.accent5,
  margin: 0,
});
T(
  s,
  "• AVB (J = 0.092): textbook P/A +1.46, R² 0.99999, UI 0.001 — yet backs up (−0.036 L/s)! Sharp blue spikes (|H2|/|H1| = 0.66) alias backwards; pure H1 crawls straight forward (+0.027, str 0.984).\n• AVA (J = 0.634, 87% of J): locked (P/A −0.15) with massive dorsal DC bias (dc/H1 = 2.31 → solid red).",
  { x: 9.1, y: 1.74, w: 3.45, h: 2.15, fontSize: 12.1, margin: 0 }
);

card(s, 8.92, 4.12, 3.81, 2.7, "x4 callout", C.background2, C.accent1);
T(s, "×4 steady (J = 1.503)", {
  x: 9.1,
  y: 4.22,
  w: 3.45,
  h: 0.34,
  fontSize: 15,
  bold: true,
  color: C.accent1,
  margin: 0,
});
T(
  s,
  "• Much cleaner, balanced red/blue waveform (pk asym +0.02, H2/H1 = 0.13) — looks promising!\n• AVB fails (−0.012 L/s) because seg 0–4 stay near-synchronous while seg 5 flips antiphase (+0.395 tail jump visible at u > 0.72), yet UI was gated off.\n• AVA stays locked near-vertical (P/A −0.19).",
  { x: 9.1, y: 4.6, w: 3.45, h: 2.15, fontSize: 12.1, margin: 0 }
);
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Here are BOTH Phase 2 steady-state finalists shown side-by-side as AVB (Forward) | AVA (Backward) realized body curvature κ.\n" +
  "• Top (×10 steady, J = 0.731): AVB has sharp dark-blue spikes on a broad red plateau (|H2|/|H1| = 0.66, |H3|/|H1| = 0.48). At P/A = +1.46 across 6 segments, those harmonics alias backwards and push the worm in reverse (−0.036 L/s). Proof: filtering out harmonics to pure H1 crawls ruler-straight forward (+0.027 L/s, straightness 0.984)! Meanwhile AVA is locked (P/A = −0.15) and nearly solid red (dc/H1 = 2.31).\n" +
  "• Bottom (×4 steady, J = 1.503): notice how much cleaner and more symmetric the red/blue bands are! The reason AVB still stalled (−0.012 L/s) is right there at the bottom of the left panel (u > 0.72): segments 0–4 move almost in lockstep, then segment 5 flips antiphase (+0.395 cycles) — and our old loss gave UI = 0 because P/A was outside [1.24, 1.63].\n" +
  "TRANSITION: Let's look at the exact loss breakdown across all four runs to see why the old score rewarded this."
);

// ============================================================================
// SLIDE 7 — Exact Loss Breakdown across all 4 finalists
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Loss breakdown: four structural flaws in the current score", { placeholder: "title" });
styledTable(
  s,
  [
    ["Model · Cmd (rest)", "P/A", "pa", "dv", "lin", "ui", "stab", "J_c", "Body v (+ fwd / − bwd)"],
    ["P1 ×4 gen 900 · AVB", "+0.73", "0.506 (80%)", "0.097", "0.031", "0.000", "—", "0.635", "+0.059 (+0.083 late)"],
    ["P1 ×4 gen 900 · AVA", "−0.64", "0.074 (36%)", "0.095", "0.034", "0.000", "—", "0.203", "−0.065 (breaks >30 s)"],
    ["P1 ×10 gen 731 · AVB", "−0.06", "1.303 (97%)", "0.035", "0.004", "0.000", "—", "1.342", "−0.018 (bursts)"],
    ["P2 ×4 steady · AVB", "+0.57", "0.673 (73%)", "0.038", "0.135", "0.000*", "0.071", "0.916", "−0.012 (+0.395 tail jump)"],
    ["P2 ×4 steady · AVA", "−0.19", "0.523 (89%)", "0.021", "0.028", "0.000", "0.011", "0.587", "+0.004 (locked/stalled)"],
    ["P2 ×10 steady · AVB", "+1.46", "0.000 (0%)", "0.057", "0.000", "0.007", "0.028", "0.092", "−0.036 (aliased H2/H3)"],
    ["P2 ×10 steady · AVA", "−0.15", "0.561 (88%)", "0.007", "0.054", "0.000", "0.004", "0.634", "+0.006 (DC=2.31, stalled)"],
  ],
  {
    x: M,
    y: 1.25,
    w: CW,
    colW: [2.35, 0.85, 1.45, 0.85, 0.85, 0.9, 0.85, 0.9, 3.13],
    fontSize: 11.8,
    rowH: 0.42,
    highlightRows: [1, 6, 7],
  }
);

const flaws = [
  ["1. Overscaled P/A dominates", "pa accounts for 73–97% of J; P1 ×4 gen 900 pays 0.506 just for sitting at P/A = +0.73!"],
  ["2. UI gated off outside band", "*P2 ×4 AVB dumps +0.395 on its last step (ui_raw = 0.264) yet pays ui = 0.000."],
  ["3. Additive J_AVB + J_AVA", "DE trades away AVA (87% of J in P2 ×10) while perfecting AVB to 0.092."],
  ["4. Blind to waveform & DC", "Zero penalty for dc/H1 = 2.31 (P2 ×10 AVA) or sharp H2/H3 pulses (AVB)."],
];
flaws.forEach(([h, d], i) => {
  const x = M + i * 3.07;
  card(s, x, 5.05, 2.92, 1.78, `flaw ${i + 1}`);
  T(s, h, { x: x + 0.14, y: 5.15, w: 2.64, h: 0.45, fontSize: 13.5, bold: true, color: C.accent5, margin: 0 });
  T(s, d, { x: x + 0.14, y: 5.65, w: 2.64, h: 1.1, fontSize: 12, margin: 0 });
});
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Looking at where every point of J actually comes from reveals 4 exact flaws:\n" +
  "• 1) P/A swallows 73–97% of the score! Notice row 1: our best forward crawler (×4 gen 900, P/A = +0.73) gets hit with a 0.506 penalty just for being below the full-worm 1.24 target — which we're about to prove is actually the OPTIMAL span for 6 segments!\n" +
  "• 2) Look at P2 ×4 AVB (row 4): it put almost zero lag on segments 0–4 and dumped +0.395 cycles onto the last segment (tail wagging antiphase), yet paid ui = 0.000 because UI was gated off outside [1.24, 1.63].\n" +
  "• 3) Additive J_AVB + J_AVA lets DE sacrifice one direction to polish the other.\n" +
  "• 4) The scorer has zero awareness of DC bias or harmonic shape.\n" +
  "TRANSITION: Rather than patching these ad hoc, we stepped back and asked: how does simple-worm actually move a 6-segment rod?"
);

// ============================================================================
// SLIDE 8 — How simple-worm actually moves a 6-segment rod
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Stepping back: how simple-worm actually moves a 6-segment rod", { placeholder: "title" });
T(
  s,
  "Before writing a new loss, we inspected simple_worm/worm.py and src/body.py to see what forces drive the rod and what constraints our 6-segment circuit imposes.",
  { x: M, y: 1.24, w: CW, h: 0.58, fontSize: 15.5, margin: 0 }
);
cards2x2(
  s,
  [
    [
      "Overdamped anisotropic drag (K = 10)",
      "Zero inertia (Stokes flow): pushing sideways is 10× harder than sliding lengthwise. A head→tail bend pushes back on agar to slide head-first. Standing waves give zero net motion (Scallop Theorem).",
    ],
    [
      "No mechanical filtering (A = 1, B = 0)",
      "Bending moment y = A(κ − α_pref) with zero internal viscosity B = 0. Realized curvature κ tracks prescribed α almost identically (r = +0.999) — every neural distortion hits the rod directly.",
    ],
    [
      "Missing head & tail → 0.583 L span",
      "18 muscles sit on u ∈ [0.15, 0.85]; Segment 0→5 centers span only 0.583 L. Asking 6 segments for full-worm P/A = 1.45 prescribes 2.5 waves/body! Scaled Anwar band: [+0.72, +0.95] / [−0.83, −0.41].",
    ],
    [
      "Fixed peak curvature & Nyquist limit",
      "Peak |α| = 6.3 L⁻¹ is fixed, so body tilt θ_max ≈ α₀ / (2π N_waves) shrinks at high P/A. Across 5 discrete steps, any harmonic with step > 0.5 cycles aliases into the opposite direction.",
    ],
  ],
  1.95,
  2.42,
  (i) => ["F", "κ", "L", "λ"][i],
  C.accent2
);
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Four simple physical facts from worm.py and body.py govern everything:\n" +
  "• (F) Zero inertia + drag anisotropy (K = 10): sideways drag is 10× lengthwise drag, so a travelling bend pushes off agar to slide forward; standing waves give strictly zero motion (Scallop Theorem).\n" +
  "• (κ) With B = 0 (zero internal cuticle viscosity), the rod has no mechanical low-pass filter — realized curvature κ tracks our muscle signal almost instantaneously (r = +0.999).\n" +
  "• (L) Missing head & tail: our 18 muscles only cover u ∈ [0.15, 0.85], and Segment 0 to Segment 5 center-to-center is just 0.583 L. Demanding full-worm P/A = 1.45 over 0.583 L asks for 2.5 waves per body length! Scaling Anwar's worm band to 0.583 L gives [+0.72, +0.95] forward and [−0.83, −0.41] backward.\n" +
  "• (λ) Because peak curvature is normalized to 6.3/L, packing more waves onto the body shrinks bend angle θ_max, weakening thrust — AND above P/A = 1.25, H2 aliases backwards.\n" +
  "TRANSITION: We tested all 6 wave properties directly in simple-worm with 61 controlled synthetic 6-segment waves."
);

// ============================================================================
// SLIDE 9 — Synthetic 6-segment wave sweeps (6-panel figure)
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("61 synthetic 6-segment waves in simple-worm: what actually drives speed", { placeholder: "title" });
fit(s, "sweeps_summary.png", [2112, 1216], M, 1.18, CW, 5.15, "Six-panel summary of 61 synthetic simple-worm wave sweeps", "sweeps fig");
T(
  s,
  "Key results: (A) Peak speed at |P/A| = 0.60–0.90 (+0.218 L/s, matching scaled 0.583 L band) — 4× drop at old band; (B) Speed ∝ f; (C) Mild taper UI = 0.08 keeps 88% speed, jumps cut 4–7× or reverse; (D–E) 5–10% D–V asymmetry kills straightness; (F) Mid-body amplitude is essential, weak ends keep 63–80%.",
  { x: M, y: 6.36, w: CW, h: 0.62, fontSize: 12.2, color: C.text2, margin: 0 }
);
s.addNotes(
  "KEY MESSAGE (walk left-to-right across the 6 panels):\n" +
  "• Every test here is a feasible 6-segment wave run through the exact same body.py mapping (K = 10, 20 s).\n" +
  "• Panel A (Span P/A): Speed peaks at P/A = 0.60–0.75 (+0.218 L/s forward held, +0.192 zero; backward P/A = −0.75 crawls −0.214 L/s backward, plotted as magnitude star showing exact symmetry) — right on top of the green 0.583 L scaled band! At the pink old full-worm band (1.24–1.63), speed drops 4× even for a pure sine.\n" +
  "• Panel B (Frequency): Pure linear speed dial (v ≈ 0.39·f L/s) with straightness ~0.99 everywhere.\n" +
  "• Panel C (Step uniformity UI): A gentle taper (UI = 0.08) keeps 88% speed (+0.191), so UI doesn't need to be ultra-strict. But tail/head jumps (like P2 ×4!) cut speed 4–7×, one wrong-sign step cuts speed 8×, and a mid-body jump reverses straight backwards (−0.118)!\n" +
  "• Panel D & E (Symmetry & Shape): A razor-sharp cliff at 5–10% D–V asymmetry (next slide zooms in!). Also notice Panel E: at P/A = 1.45, even symmetric square-like waves collapse via H3 aliasing, and asym_sharp reverses (−0.018) just like P2 ×10 steady!\n" +
  "• Panel F (Amplitude): Weak head/tail segments (even silent seg 0!) keep 63–80% speed, while a weak mid-body (seg 1–4) stalls completely (−0.005)."
);

// ============================================================================
// SLIDE 10 — The sharpest discovery: D–V symmetry cliff & circling paths
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Sharpest finding: 5–10% D–V asymmetry curls the worm into closed circles", { placeholder: "title" });
fit(s, "com_paths_diagnostics.png", [2016, 784], M, 1.22, CW, 3.85, "2D center of mass trajectories and waveform symmetry comparison", "com paths");

const take3 = [
  [
    "Symmetric non-sines crawl great",
    "Square-like plateaus (H3 = 0.26, +0.208 L/s, str 0.98) and sawtooths (sin 2θ = 0.20, +0.192 L/s, str 0.89) stay straight because dorsal and ventral peak bends match.",
    C.accent3,
  ],
  [
    "DC bias OR peak asym → circles!",
    "Just 10% DC offset (dc/H1 = 0.10) OR 10% peak asymmetry (cos 2θ = 0.10, even with DC = 0!) steers fast crawling (0.21 L/s arc) into closed circles (str < 0.12).",
    C.accent5,
  ],
  [
    "Explains all 4 real DE circuits",
    "P2 ×10 AVA has dc/H1 = 2.31 (pk asym +0.72); AVB has dc = 0.42 & H2 = 0.66 at P/A = 1.46. P1 ×4 gen 900 crawled best because its peaks were balanced (+0.01) at P/A = +0.73!",
    C.accent1,
  ],
];
take3.forEach(([h, d, col], i) => {
  const x = M + i * 4.11;
  card(s, x, 5.2, 3.91, 1.68, `sym card ${i + 1}`, C.background2, col);
  T(s, h, { x: x + 0.16, y: 5.3, w: 3.6, h: 0.36, fontSize: 14, bold: true, color: col, margin: 0 });
  T(s, d, { x: x + 0.16, y: 5.7, w: 3.6, h: 1.12, fontSize: 12.2, margin: 0 });
});
s.addNotes(
  "KEY MESSAGE:\n" +
  "• This was the most surprising physics result: you don't actually need a pure sine wave to crawl well — what simple-worm requires is DORSAL–VENTRAL SYMMETRY.\n" +
  "• Left plot (20 s center-of-mass paths): Pure sine (teal), symmetric square-like (dashed green, H3 = 0.26), and sawtooth (blue, sin 2θ = 0.20) all travel ~4 body lengths straight forward. Why? Look at the right plot: their dorsal (+1) and ventral (−1) peaks match.\n" +
  "• Now look at the orange curve (cos θ + c2 cos 2θ): its time-average is EXACTLY ZERO (DC = 0), yet its dorsal peak (+1.0) is narrow and deep while its ventral trough (−0.60) is wide and shallow. Because propulsion is nonlinear in curvature, unequal left/right bends steer the fast-crawling worm into tight closed circles (orange loop on left — just like the red DC-bias loop!).\n" +
  "• This ties all 4 real DE runs together: ×4 gen 900 crawled best because its peaks were balanced (+0.01) at P/A = +0.73, whereas ×10 steady had huge DC and peak asymmetry.\n" +
  "TRANSITION: Now we can map every single physical requirement 1-to-1 into a clean new loss function."
);

// ============================================================================
// SLIDE 11 — Physics requirements vs. old loss vs. new loss
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Translating body physics directly into the new loss function", { placeholder: "title" });
styledTable(
  s,
  [
    ["Wave property", "Old loss", "What simple-worm sweeps proved", "Ground-up new term"],
    [
      "Phase span P/A",
      "Full worm: [1.24, 1.63] / [−1.43, −0.71]",
      "Peak at |P/A| = 0.60–0.90 (+0.218 L/s); 4× slower & H2/H3 alias at 1.45",
      "Scaled 0.583 L band: [+0.60, +0.95] / [−0.90, −0.45], normalized",
    ],
    [
      "Step uniformity (UI)",
      "Gated OFF outside P/A band; target 0.012",
      "UI = 0.08 keeps 88% speed; tail/mid jumps cut 4–7× or reverse; 1 wrong-sign step cuts 8×",
      "Always ON for |P/A| ≥ 0.20 (hinge > 0.08) + wrong-sign step penalty",
    ],
    [
      "D–V symmetry (NEW)",
      "Not measured (only D−V fundamental phase)",
      "5–10% DC bias or peak asym (cos 2θ, DC=0) curls rod into circles; symmetric H3 is fine",
      "Penalize DC/H1 (> 0.05) + peak/H2 asymmetry (> 0.08)",
    ],
    [
      "Temporal stability",
      "Added in Phase 2 (drift_flag + drift sum)",
      "Completely eliminated 90 s drift (0/48 failures across both Phase 2 runs)",
      "Keep Phase 2 steady-state term + drift_flag ≤ 0.50",
    ],
    [
      "Mid-body amplitude",
      "Only global D−V peak-to-peak floor",
      "Silent head/weak ends keep 63–80% speed; weak mid-body (seg 1–4) stalls to −0.005",
      "Floor on min(seg 1..4 amp) / max amp (≥ 0.25)",
    ],
    [
      "AVB + AVA balance",
      "Additive J_AVB + J_AVA",
      "Additive sum let P2 ×10 sacrifice AVA (87% of J) while polishing AVB to 0.092",
      "Bottleneck focus: max(J_AVB, J_AVA) + 0.5·min",
    ],
  ],
  {
    x: M,
    y: 1.32,
    w: CW,
    colW: [1.9, 2.55, 4.15, 3.53],
    fontSize: 11.8,
    rowH: 0.78,
    highlightRows: [1, 3, 6],
  }
);
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Every single row in this table is backed directly by an experiment from the last two slides — nothing arbitrary.\n" +
  "• Highlight the 3 shaded rows as the biggest changes: (1) scaling P/A to our 0.583 L geometry, (2) adding D–V symmetry (DC + peak/H2 asymmetry) to stop circling, and (3) switching from additive J_AVB + J_AVA to bottleneck max + 0.5·min so AVA can't be abandoned.\n" +
  "• Also mention: we should check whether to measure DC/symmetry on all 18 individual muscle pairs (exact 1-to-1 match with body.py) rather than 6 segment sums.\n" +
  "TRANSITION: Here is how those pieces fit together cleanly into 3 layers."
);

// ============================================================================
// SLIDE 12 — Proposed 3-Layer Ground-Up Loss Architecture
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Proposed 3-layer loss architecture for Wednesday's Wulver runs", { placeholder: "title" });

// Layer 1
card(s, M, 1.32, CW, 1.38, "layer 1", C.background2, C.text2);
dot(s, M + 0.22, 1.78, "L1", C.text2, "dot l1");
T(s, "Layer 1 — Hard Feasibility Gates  (any failure → J_c = 1000)", {
  x: M + 0.85,
  y: 1.44,
  w: CW - 1.1,
  h: 0.36,
  fontSize: 16,
  bold: true,
  color: C.text2,
  margin: 0,
});
T(
  s,
  "Keep all proven gates: rhythmic classification (not silent/latched/irregular), enough cycles (≥ 3), no harmonic lock, D–V alternation preserved, unwrap_flag (max |Δφ_k| < 0.40 cyc), and Phase 2's drift_flag (phase_drift ≤ 0.50 cyc).",
  { x: M + 0.85, y: 1.85, w: CW - 1.1, h: 0.75, fontSize: 13.5, margin: 0 }
);

// Layer 2
card(s, M, 2.88, CW, 2.32, "layer 2", C.background2, C.accent1);
dot(s, M + 0.22, 3.8, "L2", C.accent1, "dot l2");
T(s, "Layer 2 — Physics-Grounded Single-Command Score  J_c  (balanced, O(1) terms)", {
  x: M + 0.85,
  y: 3.0,
  w: CW - 1.1,
  h: 0.36,
  fontSize: 16,
  bold: true,
  color: C.accent1,
  margin: 0,
});
T(
  s,
  [
    { text: "• Scaled P/A span: ", options: { bold: true } },
    { text: "hinge distance to [+0.60, +0.95] (AVB) / [−0.90, −0.45] (AVA), normalized by band half-width.\n" },
    { text: "• Step integrity: ", options: { bold: true } },
    { text: "UI hinge above 0.08 (active whenever |P/A| ≥ 0.20) + wrong-sign step sum + linearity (1 − R²).\n" },
    { text: "• D–V waveform symmetry: ", options: { bold: true } },
    { text: "DC offset (dc/H1 > 0.05) + peak / H2 asymmetry (> 0.08) — stops circling while permitting square/odd-harmonic pulses.\n" },
    { text: "• Rhythm & stability: ", options: { bold: true } },
    { text: "frequency band [0.25, 0.60] Hz, D–V antiphase dev, phase_drift + amp_drift, and mid-body (seg 1–4) amplitude floor.", options: {} },
  ],
  { x: M + 0.85, y: 3.42, w: CW - 1.1, h: 1.72, fontSize: 13.3, margin: 0 }
);

// Layer 3
card(s, M, 5.38, CW, 1.42, "layer 3", C.background2, C.accent2);
dot(s, M + 0.22, 5.85, "L3", C.accent2, "dot l3");
T(s, "Layer 3 — Aggregation Across Starts & Commands", {
  x: M + 0.85,
  y: 5.5,
  w: CW - 1.1,
  h: 0.36,
  fontSize: 16,
  bold: true,
  color: C.accent2,
  margin: 0,
});
T(
  s,
  "• Across K = 3 starts (rest + 2 random ICs): keep simple MEAN (smooth landscape).\n• Across commands (AVB & AVA):  J = max(J_AVB, J_AVA) + 0.5 · min(J_AVB, J_AVA)  — puts primary pressure on the lagging direction so neither AVA nor AVB can be sacrificed.",
  { x: M + 0.85, y: 5.92, w: CW - 1.1, h: 0.82, fontSize: 13.5, margin: 0 }
);
s.addNotes(
  "KEY MESSAGE:\n" +
  "• Clean 3-layer blueprint:\n" +
  "• Layer 1 (Hard gates): keep everything that already worked — especially Phase 2's drift_flag ≤ 0.50 which completely cured 90 s instability.\n" +
  "• Layer 2 (Single-command score J_c): every term is scaled to O(1) so no single metric swamps the rest. Scaled P/A puts us on the body peak; always-on UI + wrong-sign stops tail jumps; DC + peak/H2 symmetry stops circling while still allowing biological non-sinusoidal shapes; mid-body amplitude protects segments 1–4.\n" +
  "• Layer 3 (Aggregation): keep simple mean across the 3 initial conditions (keeps the optimization landscape smooth), and use max + 0.5·min across AVB and AVA so DE always prioritizes whichever direction is lagging.\n" +
  "TRANSITION: That brings us to the 4 concrete decisions we'd like your input on before launching Wednesday."
);

// ============================================================================
// SLIDE 13 — Decisions for Collaborators Today
// ============================================================================
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Decisions for today (Wulver maintenance today → launch Wednesday)", { placeholder: "title" });
T(
  s,
  "Wulver is down for maintenance today (Tuesday), giving us a clean window to align on these four choices, implement & unit-test the new score, and launch Wednesday morning.",
  { x: M, y: 1.24, w: CW, h: 0.6, fontSize: 15.5, margin: 0 }
);
cards2x2(
  s,
  [
    [
      "Scaled P/A target band",
      "Adopt the 0.583 L scaled band ([+0.60, +0.95] forward, [−0.90, −0.45] backward) matching the simple-worm speed peak — or use 0.70 L ([0.87, 1.14]) or keep the full-worm band?",
    ],
    [
      "Symmetry in DE vs. muscle filter",
      "Enforce D–V symmetry (DC + H2/peak asymmetry) directly inside the DE loss, add a biological muscle calcium low-pass filter to body.py (open since 11/03), or both?",
    ],
    [
      "Missing head & tail handling",
      "Keep ends='held' as default (with ends='zero' reported alongside), and score all 6 segments equally — or relax end segments (seg 0 / seg 5) since mid-body drives thrust?",
    ],
    [
      "Wednesday Wulver run plan",
      "Launch 300-gen ×4 and ×10 homogeneous DE with the redesigned 3-layer loss; optionally extend Phase 2 ×10 steady (gen 300 → 600) in parallel as a control.",
    ],
  ],
  1.98,
  2.4,
  (i) => "ABCD"[i],
  C.accent2
);
s.addNotes(
  "KEY MESSAGE (facilitate discussion across A–D):\n" +
  "• A) Scaled P/A band: my recommendation is the 0.583 L scaled band ([+0.60, +0.95] / [−0.90, −0.45]) because it matches BOTH the anatomy of our 6 segments AND the measured peak of simple-worm.\n" +
  "• B) Symmetry vs. muscle filter: note that a muscle calcium low-pass filter (or nonzero internal viscosity B > 0 in simple-worm) helps smooth sharp H2/H3 spikes, but it will NOT remove a constant DC bias (like ×10 AVA's dc/H1 = 2.31) — so penalizing DC/symmetry in DE is valuable either way.\n" +
  "• C) Missing head & tail: we know the model doesn't have head/tail circuits; Panel F showed weak ends still crawl at 63–80% speed, so ask how they prefer to handle seg 0 / seg 5.\n" +
  "• D) Wednesday Wulver launch: once we agree on A–C today, I'll implement and unit-test the new score tonight and launch fresh ×4 and ×10 homogeneous runs tomorrow morning."
);

(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log("wrote", OUT);
})();
