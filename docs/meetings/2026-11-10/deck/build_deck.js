// HPC update deck (2026-11-10). Run: NODE_PATH=<dir with pptxgenjs> node build_deck.js <applyTheme module path>
// Data: convergence.json (from results/de_*/gen_*.npz), best_paths_B.png (results/de_compare_2026-11-09/scripts/plot_best_paths_B.py);
// body speeds from results/de_compare_2026-11-09/*.json and round3/*.json (one rest start, B = head/tail held).
const path = require("path");
const fs = require("fs");
const pptxgen = require("pptxgenjs");
const JSZip = require("jszip");
const { applyTheme } = require(process.argv[2]);
const HERE = __dirname;
const OUT = path.join(HERE, "..", "2026-11-10_hpc_update.pptx");

const THEME = {
  name: "DoO Agar", headFontFace: "Cambria", bodyFontFace: "Calibri",
  colors: { dk1: "1A1A1A", lt1: "FFFFFF", dk2: "16323F", lt2: "EEF3F2", accent1: "1B7A8C", accent2: "D9822B",
            accent3: "6B8F71", accent4: "8A9BA8", accent5: "B5473A", accent6: "C9D6D3", hlink: "1B7A8C", folHlink: "6B8F71" },
};
const HEX = THEME.colors;

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "DoO HPC update: fictive score vs crawling";
const C = pres.SchemeColor;
const W = 13.333, M = 0.6;

pres.defineSlideMaster({
  title: "DARK", background: { color: C.text2 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: M, y: 2.2, w: W - 2 * M, h: 1.8, fontSize: 40, bold: true, color: C.background1, valign: "bottom", align: "left" }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: M, y: 4.2, w: W - 2 * M, h: 1.2, fontSize: 18, color: C.accent6, valign: "top" }, text: "" } },
  ],
});
pres.defineSlideMaster({
  title: "LIGHT", background: { color: C.background1 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: M, y: 0.4, w: W - 2 * M, h: 0.9, fontSize: 32, bold: true, color: C.text2, valign: "middle", align: "left" }, text: "" } },
    { text: { text: "DoO · HPC search update · 10 Nov 2026", options: { x: M, y: 7.0, w: 6, h: 0.3, fontSize: 10, color: C.accent4, margin: 0 } } },
  ],
  slideNumber: { x: W - M - 0.6, y: 7.0, w: 0.6, h: 0.3, fontSize: 10, color: C.accent4, align: "right" },
});

const T = (s, text, o) => s.addText(text, { isTextBox: true, fontSize: 14, color: C.text1, valign: "top", ...o });
const card = (s, x, y, w, h, name) => s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, rectRadius: 0.12, fill: { color: C.background2 }, line: { color: C.background2 }, objectName: name });
const dot = (s, x, y, n, col, name) => {
  s.addShape(pres.shapes.OVAL, { x, y, w: 0.5, h: 0.5, fill: { color: col }, line: { color: col }, objectName: name });
  T(s, String(n), { x, y, w: 0.5, h: 0.5, fontSize: 16, bold: true, color: C.background1, align: "center", valign: "middle", margin: 0 });
};

// 1. Title
pres.addSection({ title: "Summary" });
let s = pres.addSlide({ masterName: "DARK", sectionTitle: "Summary" });
s.addText("A lower fictive score did not give a better crawler", { placeholder: "title" });
s.addText("What the Wulver differential-evolution searches found, and what the simulated body says about them (runs of 3–9 Nov 2026)", { placeholder: "body" });
s.addNotes("One message: the fictive optimization works as an optimizer, but at the top of the population its score no longer ranks how well the worm crawls. That motivates putting locomotion into the selection.");

// 2. Three numbers
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Summary" });
s.addText("Three numbers from the searches", { placeholder: "title" });
const stats = [
  ["1.32 → 1.04", "Fictive cost of the best point after 300 generations of the ×4 search", C.text2],
  ["3× slower", "Forward crawl of that final point: 0.025 vs 0.076 body lengths/s at generation 100", C.accent2],
  ["1.77", "Best cost of the ×10 search after 200 generations; that point barely moves the body", C.accent1],
];
stats.forEach(([big, lab, col], i) => {
  const x = M + i * 4.13, w = 3.83;
  card(s, x, 1.8, w, 3.9, `stat card ${i + 1}`);
  T(s, big, { x: x + 0.3, y: 2.2, w: w - 0.6, h: 1.4, fontSize: 40, bold: true, color: col, fontFace: THEME.headFontFace, margin: 0, valign: "middle" });
  T(s, lab, { x: x + 0.3, y: 3.8, w: w - 0.6, h: 1.6, fontSize: 16, margin: 0 });
});
T(s, "Cost J: lower is better, summed over the forward (AVB) and backward (AVA) commands, mean of 3 starting states. Speeds: one rest start, rod time unit assumed 1 s.",
  { x: M, y: 6.1, w: W - 2 * M, h: 0.6, fontSize: 12, color: C.accent4, margin: 0 });
s.addNotes("Lower fictive cost, worse crawling. The ×10 search, with a much larger box, has not beaten the ×4 search and its best points do not crawl.");

// 3. Search setup
pres.addSection({ title: "Method" });
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Method" });
s.addText("Seven parameters, scored on the fictive pattern", { placeholder: "title" });
card(s, M, 1.6, 5.6, 5.1, "parameters card");
T(s, "Free parameters (log space)", { x: M + 0.3, y: 1.8, w: 5.0, h: 0.5, fontSize: 20, bold: true, color: C.text2, fontFace: THEME.headFontFace, margin: 0 });
T(s, [
  { text: "Synapse strengths G_syne, G_syni", options: { bullet: true, breakLine: true } },
  { text: "One gap-junction strength (within and between segments)", options: { bullet: true, breakLine: true } },
  { text: "Command drives I_AVA, I_AVB", options: { bullet: true, breakLine: true } },
  { text: "Recovery τ_w and slope g_w (floor 1.0)", options: { bullet: true, breakLine: true } },
  { text: "Everything else at model defaults", options: { bullet: true } },
], { x: M + 0.3, y: 2.4, w: 5.0, h: 2.6, fontSize: 16, paraSpaceAfter: 6, margin: 0 });
T(s, "Two boxes: default ÷4…×4 (population 20) and ÷10…×10 (population 40). scipy differential evolution, rand1bin.",
  { x: M + 0.3, y: 5.2, w: 5.0, h: 1.3, fontSize: 14, color: C.text2, margin: 0 });
const terms = [
  ["Wave span (P/A)", "AVB +1.24 to +1.63, AVA −1.43 to −0.71 cycles (Anwar 2023 draft)"],
  ["Dorsal–ventral antiphase", "penalise deviation from half a cycle"],
  ["Frequency", "0.25–0.6 Hz band (ours, around the worm's ~0.37 Hz)"],
  ["Straight wave", "1 − R² of phase lag against segment"],
  ["Even spacing (UI)", "lower is better; counts only when the span is in its band"],
];
T(s, "Cost J per command", { x: 6.7, y: 1.6, w: 6.0, h: 0.5, fontSize: 20, bold: true, color: C.text2, fontFace: THEME.headFontFace, margin: 0 });
terms.forEach(([h, d], i) => {
  dot(s, 6.7, 2.25 + i * 0.85, i + 1, C.accent1, `term marker ${i + 1}`);
  T(s, h, { x: 7.4, y: 2.2 + i * 0.85, w: 5.3, h: 0.35, fontSize: 16, bold: true, margin: 0 });
  T(s, d, { x: 7.4, y: 2.55 + i * 0.85, w: 5.3, h: 0.35, fontSize: 14, color: C.text2, margin: 0 });
});
T(s, "A failed rhythm costs 1000. Each candidate: 2 commands × 3 starts × 30 s; the last 20 s are scored.",
  { x: 6.7, y: 6.4, w: 6.0, h: 0.4, fontSize: 12, color: C.accent4, margin: 0 });
s.addNotes("The score is entirely about the fictive pattern: spans, antiphase, frequency, wave straightness and spacing. Nothing in it measures body movement.");

// 3a–3e. One slide per cost term
// Left card: what it measures, the equation (eq/*.png from make_equations.py), why the term was chosen, target and weight.
// Right: the term's own picture. Weights (1, 1, 0.5, 0.5, 5) are the 10/5 campaign-design defaults (no derivation recorded).
const EQS = JSON.parse(fs.readFileSync(path.join(HERE, "eq", "sizes.json")));
const VX = 7.2, VW = W - M - 7.2; // visual column
const label = (t) => ({ text: t + "  ", options: { bold: true, color: C.accent1 } });
const termSlide = (title, n, eq, measures, why, target, foot, notes) => {
  const sl = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Method" });
  sl.addText(title, { placeholder: "title" });
  card(sl, M, 1.55, 6.3, 4.95, "term explanation card");
  dot(sl, M + 0.3, 1.75, n, C.accent1, "term number");
  T(sl, [label("Measures"), { text: measures }], { x: M + 1.0, y: 1.72, w: 5.0, h: 0.6, fontSize: 14, margin: 0, valign: "middle" });
  const [ew, eh] = EQS[eq], k = Math.min(5.7 / ew, 1.3 / eh, 1);
  sl.addImage({ path: path.join(HERE, "eq", eq + ".png"), x: M + 0.3, y: 2.38, w: ew * k, h: eh * k, altText: `Equation for the ${title.split(":")[0].toLowerCase()} term`, objectName: "term equation" });
  T(sl, [label("Why this term"), { text: why }], { x: M + 0.3, y: 3.8, w: 5.7, h: 1.65, fontSize: 14, margin: 0 });
  T(sl, [label("Target and weight"), { text: target }], { x: M + 0.3, y: 5.5, w: 5.7, h: 0.9, fontSize: 14, margin: 0 });
  T(sl, foot, { x: M, y: 6.6, w: W - 2 * M, h: 0.35, fontSize: 12, color: C.accent4, margin: 0 });
  sl.addNotes(notes);
  return sl;
};
// Number line helper: value range [a, b] mapped onto x0..x1 at height y
const numberLine = (sl, a, b, x0, x1, y, ticks, fmt) => {
  const X = (v) => x0 + (v - a) / (b - a) * (x1 - x0);
  sl.addShape(pres.shapes.LINE, { x: x0, y, w: x1 - x0, h: 0, line: { color: C.text2, width: 1.25 }, objectName: "number line" });
  ticks.forEach((t) => {
    sl.addShape(pres.shapes.LINE, { x: X(t), y: y - 0.06, w: 0, h: 0.12, line: { color: C.text2, width: 1 }, objectName: `tick ${t}` });
    T(sl, fmt(t), { x: X(t) - 0.4, y: y + 0.1, w: 0.8, h: 0.3, fontSize: 12, color: C.text2, align: "center", margin: 0 });
  });
  return X;
};
const band = (sl, X, lo, hi, y, h, col, label, name) => {
  sl.addShape(pres.shapes.RECTANGLE, { x: X(lo), y: y - h, w: X(hi) - X(lo), h, fill: { color: col, transparency: 70 }, line: { color: col, width: 1 }, objectName: name });
  T(sl, label, { x: X(lo) - 0.6, y: y - h - 0.38, w: X(hi) - X(lo) + 1.2, h: 0.32, fontSize: 12, bold: true, color: col, align: "center", margin: 0 });
};
const marker = (sl, X, v, y, col, label, name, above) => {
  sl.addShape(pres.shapes.OVAL, { x: X(v) - 0.09, y: y - 0.09, w: 0.18, h: 0.18, fill: { color: col }, line: { color: C.background1, width: 1 }, objectName: name });
  T(sl, label, { x: X(v) - 0.7, y: above ? y - 0.5 : y + 0.16, w: 1.4, h: 0.3, fontSize: 11, color: C.text2, align: "center", margin: 0 });
};
const chartText = {
  catAxisLabelColor: C.text2, valAxisLabelColor: C.text2, catAxisLabelFontFace: "+mn-lt", valAxisLabelFontFace: "+mn-lt", catAxisLabelFontSize: 11, valAxisLabelFontSize: 11,
  valAxisTitleFontFace: "+mn-lt", catAxisTitleFontFace: "+mn-lt", valAxisTitleColor: C.text2, catAxisTitleColor: C.text2, valAxisTitleFontSize: 12, catAxisTitleFontSize: 12,
  showLegend: true, legendPos: "t", legendFontFace: "+mn-lt", legendFontSize: 12, legendColor: C.text2,
};

// Term 1: span
let ts = termSlide("Wave span: how far the wave travels along the body", 1, "span",
  "How far the D−V wave lags from segment 0 (head) to segment 5, in cycles; + = head leads.",
  "This is the body wave itself: its length and its direction. The 2023 draft measured it in crawling worms, so we score against the same bands. A band, not one value: anywhere inside the worm's measured range costs 0, so the search is not pushed toward a single number within normal variation.",
  "AVB +1.24 to +1.63, AVA −1.43 to −0.71 cycles (Anwar 2023 draft). Search weight 1 (working default, not tuned).",
  "X_s: phasor of segment s's D−V signal at f. Points shown are the rest start. This term is most of what is left of J at every best point.",
  "The worm's body holds about one and a half wavelengths. Our forward wave covers about half a cycle, so this term is the largest part of AVB's cost.");
let X = numberLine(ts, -2, 2, VX + 0.3, W - M - 0.1, 4.6, [-2, -1, 0, 1, 2], (t) => (t > 0 ? "+" : t < 0 ? "−" : "") + Math.abs(t));
band(ts, X, -1.43, -0.71, 4.6, 0.9, C.accent2, "AVA band", "AVA band");
band(ts, X, 1.24, 1.63, 4.6, 0.9, C.accent1, "AVB band", "AVB band");
marker(ts, X, -0.677, 4.6, C.accent4, "J 1.32", "AVA old best", true);
marker(ts, X, 0.476, 4.6, C.accent4, "J 1.32", "AVB old best", true);
marker(ts, X, 0.507, 5.2, C.text2, "J 1.04", "AVB new best", false);
marker(ts, X, -0.664, 5.2, C.text2, "J 1.04", "AVA new best", false);
ts.addShape(pres.shapes.LINE, { x: X(0.507), y: 5.2, w: X(1.24) - X(0.507), h: 0, line: { color: C.accent5, width: 1.5, dashType: "dash", endArrowType: "triangle" }, objectName: "distance arrow" });
T(ts, "d = 0.73", { x: X(0.507) + 0.3, y: 4.87, w: 1.2, h: 0.3, fontSize: 12, bold: true, color: C.accent5, margin: 0 });
T(ts, "Phase lag, segment 5 behind segment 0 (cycles)", { x: VX, y: 5.85, w: VW, h: 0.3, fontSize: 12, color: C.accent4, align: "center", margin: 0 });

// Term 2: dorsal–ventral antiphase
ts = termSlide("Antiphase: dorsal and ventral should alternate", 2, "dv",
  "How far each segment's dorsal and ventral muscles are from half a cycle apart.",
  "A segment bends only if its two sides alternate; sides in phase cancel. Folding the phase into [0, ½] scores an early or a late side the same. The campaign design aimed for a deviation below 0.1; runs where most segments lose alternation fail outright (cost 1000).",
  "0 (design aim below 0.1). Search weight 1 (working default, not tuned).",
  "X^D_s, X^V_s: phasors of segment s's summed dorsal and ventral muscles. Illustration with ideal sine waves; 0.09 is the J 1.04 point's AVB value (rest start).",
  "This term is small at every best point, 0.04 to 0.11. It doubled for AVB between the J 1.32 and J 1.04 points, a candidate for the slower crawl.");
const tt = Array.from({ length: 81 }, (_, i) => i / 40);
ts.addChart(pres.charts.LINE, [
  { name: "Dorsal", labels: tt.map((t) => t.toFixed(2)), values: tt.map((t) => Math.sin(2 * Math.PI * t)) },
  { name: "Ventral, ½ cycle (term 0)", labels: tt.map((t) => t.toFixed(2)), values: tt.map((t) => Math.sin(2 * Math.PI * (t - 0.5))) },
  { name: "Ventral, 0.41 cycle (term 0.09)", labels: tt.map((t) => t.toFixed(2)), values: tt.map((t) => Math.sin(2 * Math.PI * (t - 0.41))) },
], {
  ...chartText, x: VX, y: 1.55, w: VW, h: 4.9, chartColors: [HEX.accent1, HEX.accent4, HEX.accent2], lineSize: 2, lineDataSymbol: "none",
  valAxisMinVal: -1.2, valAxisMaxVal: 1.2, valAxisHidden: true, catAxisLabelFrequency: 20, catAxisTitle: "Time (cycles)", showCatAxisTitle: true,
  catAxisMajorTickMark: "none", valGridLine: { style: "none" }, catGridLine: { style: "none" }, objectName: "antiphase illustration",
});

// Term 3: frequency
ts = termSlide("Frequency: a crawling rhythm", 3, "freq",
  "The rhythm frequency of the D−V signal, after detrending.",
  "Keeps the rhythm at crawling speed. Worm rhythms vary: 0.30 Hz on agar (Fang-Yen 2010), forward modes at 0.47 and 0.17 Hz (Deng 2021), backward 0.08–0.44 Hz (Haspel 2010). We chose one wide band around the draft's forward cycle of about 2.7 s (0.37 Hz), free inside. Under review: AVA may need a lower band.",
  "0.25–0.6 Hz (our choice). Search weight 0.5 (working default, not tuned).",
  "Points shown are the rest start. Only the ×10 gen-200 (final) point pays this term (AVA 0.80 Hz: 0.5 × 0.20 = 0.10).",
  "The band is wide, so this term rarely counts. It allowed AVB to drop from 0.55 to 0.45 Hz at no cost.");
X = numberLine(ts, 0, 1, VX + 0.3, W - M - 0.1, 4.2, [0, 0.25, 0.5, 0.75, 1], (t) => t.toFixed(2));
band(ts, X, 0.25, 0.6, 4.2, 0.9, C.accent3, "scored band 0.25–0.6 Hz", "frequency band");
ts.addShape(pres.shapes.LINE, { x: X(0.3), y: 3.1, w: 0, h: 1.1, line: { color: C.text2, width: 1.25, dashType: "dash" }, objectName: "worm frequency" });
T(ts, "worm 0.30", { x: X(0.3) - 1.3, y: 3.1, w: 1.2, h: 0.3, fontSize: 11, color: C.text2, align: "right", margin: 0 });
marker(ts, X, 0.412, 4.8, C.accent2, "AVA J 1.04", "AVA new best", false);
marker(ts, X, 0.453, 5.35, C.accent1, "AVB J 1.04", "AVB new best", false);
marker(ts, X, 0.546, 5.9, C.accent1, "AVB J 1.32", "AVB old best", false);
marker(ts, X, 0.801, 4.8, C.accent5, "AVA ×10 final", "AVA x10 point", false);

// Term 4: straightness of the wave
const lagSteps = [0.034, 0.01, 0.201, 0.257, 0.005]; // ×4 J 1.042 point, AVB, rest start
const lag = [0]; lagSteps.forEach((d) => lag.push(+(lag[lag.length - 1] + d).toFixed(3)));
const xs = [0, 1, 2, 3, 4, 5], mx = 2.5, my = lag.reduce((a, b) => a + b) / 6;
const slope = xs.reduce((a, x, i) => a + (x - mx) * (lag[i] - my), 0) / xs.reduce((a, x) => a + (x - mx) ** 2, 0);
ts = termSlide("Straightness: a steady wave, not one in bursts", 4, "lin",
  "Whether the lag grows steadily from segment to segment.",
  "P/A counts only the total lag, and the same total can come from one sudden jump between two segments. A travelling wave adds lag at a steady rate, so lag against segment is a straight line. The campaign design aimed for R² of at least 0.9.",
  "R² = 1, term 0 (design aim R² ≥ 0.9). Search weight 0.5 (working default, not tuned).",
  "Example: the J 1.04 point, AVB, rest start; R² = 0.886, so this run pays 0.5 × 0.114 = 0.057.",
  "Here most of the lag builds between segments 2 and 4; the head and tail segments move almost together. A straight-line fit still explains 89% of the variance.");
ts.addChart(pres.charts.LINE, [
  { name: "Measured lag", labels: xs.map(String), values: lag },
  { name: "Straight-line fit", labels: xs.map(String), values: xs.map((x) => +(my + slope * (x - mx)).toFixed(3)) },
], {
  ...chartText, x: VX, y: 1.55, w: VW, h: 4.9, chartColors: [HEX.accent1, HEX.accent4], lineSize: 2, lineDataSymbol: "circle", lineDataSymbolSize: 8,
  valAxisMinVal: -0.1, valAxisMaxVal: 0.6, valAxisLabelFormatCode: "0.0", valAxisTitle: "Lag behind segment 0 (cycles)", showValAxisTitle: true, catAxisTitle: "Segment (0 = head)", showCatAxisTitle: true,
  valGridLine: { color: HEX.lt2, size: 0.75 }, catGridLine: { style: "none" }, objectName: "lag chart",
});

// Term 5: unevenness (UI)
const share = lagSteps.map((d) => +(d / lagSteps.reduce((a, b) => a + b)).toFixed(3));
ts = termSlide("Unevenness: each step carries its share", 5, "ui",
  "How evenly the span is shared among the 5 steps between segments (undulatory index, UI).",
  "The 2023 draft's measure of regular undulation; worms score 0.012 ± 0.010 forward and 0.041 ± 0.024 backward. Counted only with P/A in its band, as in the draft: with a short span each share δ_s / P/A blows up as P/A nears 0. Capped at 0.4 so no valid run can approach the failure cost.",
  "Lower is better; 0 = perfectly even. Search weight 5 (working default, not tuned).",
  "Same run as the straightness slide: UI = 0.21, but P/A is outside the band, so it adds nothing to J.",
  "Weight 5 makes this the strongest term once the span is right. Because of the in-band gate it has been zero at every best point except one start of the ×10 gen-100 point. The term minimises UI; it does not aim for the worm's value (Chris, 11/10: keep as is).");
ts.addChart(pres.charts.BAR, [
  { name: "This run", labels: ["0→1", "1→2", "2→3", "3→4", "4→5"], values: share },
  { name: "Perfectly even", labels: ["0→1", "1→2", "2→3", "3→4", "4→5"], values: [0.2, 0.2, 0.2, 0.2, 0.2] },
], {
  ...chartText, x: VX, y: 1.55, w: VW, h: 4.9, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent1, HEX.accent6],
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00", dataLabelFontSize: 11, dataLabelFontFace: "+mn-lt", dataLabelColor: C.text2,
  valAxisMinVal: 0, valAxisMaxVal: 0.6, valAxisLabelFormatCode: "0.0", valAxisTitle: "Share of the span", showValAxisTitle: true, catAxisTitle: "Segment step", showCatAxisTitle: true,
  valGridLine: { color: HEX.lt2, size: 0.75 }, catGridLine: { style: "none" }, objectName: "share chart",
});

// 4. Pipeline
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Method" });
s.addText("From circuit to crawling body", { placeholder: "title" });
const steps = [
  ["Network", "102 cells, 30 s under the AVA or AVB drive"],
  ["Muscle signal", "Dorsal minus ventral voltage at 18 muscle positions over 0.15–0.85 of body length"],
  ["Body", "simple-worm rod (95 points); the signal is the preferred curvature, peak 6.3 per body length"],
  ["Measure", "Speed in the commanded direction (body lengths/s) and path straightness"],
];
steps.forEach(([h, d], i) => {
  const x = M + i * 3.1, w = 2.75;
  card(s, x, 1.8, w, 2.9, `pipeline step ${i + 1}`);
  dot(s, x + 0.25, 2.05, i + 1, C.text2, `step marker ${i + 1}`);
  T(s, h, { x: x + 0.25, y: 2.7, w: w - 0.5, h: 0.45, fontSize: 18, bold: true, color: C.text2, margin: 0 });
  T(s, d, { x: x + 0.25, y: 3.2, w: w - 0.5, h: 1.4, fontSize: 14, margin: 0 });
  if (i < 3) s.addShape(pres.shapes.CHEVRON, { x: x + w + 0.1, y: 3.05, w: 0.15, h: 0.3, fill: { color: C.accent4 }, line: { color: C.accent4 }, objectName: `arrow ${i + 1}` });
});
T(s, "Choices made along the way", { x: M, y: 5.0, w: 6, h: 0.4, fontSize: 18, bold: true, color: C.text2, margin: 0 });
T(s, [
  { text: "Muscle positions follow Haspel & O'Donovan 2011; wiring unchanged", options: { bullet: true, breakLine: true } },
  { text: "Head and tail keep the end muscles' values (B). Straight ends (C) give the same paths, 10–25% slower", options: { bullet: true, breakLine: true } },
  { text: "Peak curvature from crawling kinematics (Shen et al. 2011), assuming a 1 mm worm", options: { bullet: true } },
], { x: M, y: 5.45, w: W - 2 * M, h: 1.4, fontSize: 14, paraSpaceAfter: 4, margin: 0 });
s.addNotes("Open loop: the circuit drives the body, the body does not feed back. Holding the ends fixed an earlier spline artifact that halved speed.");

// 5. Convergence (native line chart)
pres.addSection({ title: "Results" });
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Results" });
s.addText("The ×4 search has settled; the ×10 is still spread out", { placeholder: "title" });
const cv = JSON.parse(fs.readFileSync(path.join(HERE, "convergence.json")));
const STEP = 2, G = [];
for (let g = 1; g <= 300; g += STEP) G.push(g); // gen 0 skipped: its median is the failure penalty
const at = (r, key) => G.map((g) => { const i = cv[r].gen.indexOf(g); return i < 0 ? null : cv[r][key][i]; });
s.addChart(pres.charts.LINE, [
  { name: "×4 best", labels: G.map(String), values: at("x4", "best") },
  { name: "×4 median", labels: G.map(String), values: at("x4", "median") },
  { name: "×10 best", labels: G.map(String), values: at("x10", "best") },
  { name: "×10 median", labels: G.map(String), values: at("x10", "median") },
], {
  x: M, y: 1.5, w: 8.2, h: 5.3, chartColors: [HEX.accent1, HEX.accent6, HEX.accent2, "F0C9A3"], lineSize: 2, lineDataSymbol: "none",
  valAxisMinVal: 0.9, valAxisMaxVal: 3.0, valAxisTitle: "Cost J (lower is better)", showValAxisTitle: true, catAxisTitle: "Generation", showCatAxisTitle: true,
  catAxisLabelFrequency: 25, catAxisMajorTickMark: "none", catAxisLabelColor: C.text2, valAxisLabelColor: C.text2, valAxisLabelFontFace: "+mn-lt", catAxisLabelFontFace: "+mn-lt",
  valAxisTitleFontFace: "+mn-lt", catAxisTitleFontFace: "+mn-lt", valAxisTitleColor: C.text2, catAxisTitleColor: C.text2, valAxisTitleFontSize: 12, catAxisTitleFontSize: 12,
  catAxisLabelFontSize: 11, valAxisLabelFontSize: 11, valGridLine: { color: HEX.lt2, size: 0.75 }, catGridLine: { style: "none" },
  showLegend: true, legendPos: "t", legendFontFace: "+mn-lt", legendFontSize: 12, legendColor: C.text2, objectName: "convergence chart",
});
card(s, 9.2, 1.6, 3.53, 5.1, "convergence commentary");
T(s, [
  { text: "×4 box", options: { bold: true, color: C.accent1, breakLine: true } },
  { text: "Best 1.042 since generation 170; population has converged. Best point sits at the upper limit of G_syni.", options: { breakLine: true } },
  { text: " ", options: { breakLine: true } },
  { text: "×10 box", options: { bold: true, color: C.accent2, breakLine: true } },
  { text: "Best 1.818 → 1.770 at generation 169, in a very different regime. Population still widely spread." },
], { x: 9.45, y: 1.85, w: 3.05, h: 4.7, fontSize: 15, margin: 0 });
s.addNotes("Both searches were resumed twice on Wulver. In log space the ×10 box is about 35 times the volume of the ×4 box; doubling the population did not compensate.");

// 5b. Parameters of the points we present (best members, from results/de_*/gen_*.npz)
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Results" });
s.addText("The points we present: their parameters", { placeholder: "title" });
{
  const H = (t, o = {}) => ({ text: t, options: { bold: true, color: C.text2, fill: { color: C.background2 }, ...o } });
  const N = (t, o = {}) => ({ text: t, options: { align: "right", ...o } });
  const EDGE = { bold: true, color: C.accent5 };
  const rows = [
    ["G_syne (nS)", "0.07", "0.0175–0.28", "0.007–0.7", "0.0422", "0.0412", "0.0342", "0.318"],
    ["G_syni (nS)", "0.05", "0.0125–0.20", "0.005–0.5", ["0.185", EDGE], ["0.178", EDGE], "0.0818", "0.327"],
    ["G_gap (nS)", "0.03", "0.0075–0.12", "0.003–0.3", "0.0235", "0.0206", "0.0109", "0.0394"],
    ["I_AVA (pA)", "3.0", "0.75–12", "0.3–30", "3.83", "3.13", "3.88", "7.72"],
    ["I_AVB (pA)", "2.5", "0.625–10", "0.25–25", "4.41", "3.96", "3.46", "0.902"],
    ["τ_w (ms)", "400", "100–1600", "40–4000", "1139", "1209", "1095", "1842"],
    ["g_w", "1.03", "1.0–4.12", "1.0–10.3", "1.30", "1.19", "1.33", "6.91"],
    ["Cost J", "2.50", "", "", "1.324", "1.042", "1.818", "1.770"],
  ];
  const head = [H("Parameter"), H("Default", { align: "right" }), H("×4 range", { align: "right" }), H("×10 range", { align: "right" }),
    H("×4 gen 100", { align: "right", color: C.accent1 }), H("×4 gen 300 (final)", { align: "right", color: C.accent1 }),
    H("×10 gen 100", { align: "right", color: C.accent2 }), H("×10 gen 200 (final)", { align: "right", color: C.accent2 })];
  const body = rows.map((r, i) => r.map((v, j) => {
    const [t, o] = Array.isArray(v) ? v : [v, {}];
    const last = i === rows.length - 1 ? { bold: true } : {};
    return j === 0 ? { text: t, options: { bold: true, ...last } } : N(t, { ...last, ...o, color: j < 4 && !o.color ? C.accent4 : (o.color || C.text1) });
  }));
  s.addTable([head, ...body], {
    x: M, y: 1.55, w: W - 2 * M, colW: [1.75, 1.05, 1.5, 1.4, 1.35, 1.65, 1.35, 2.08], fontSize: 14, fontFace: THEME.bodyFontFace, color: C.text1,
    border: { type: "solid", pt: 0.75, color: HEX.accent6 }, rowH: 0.48, valign: "middle", margin: [0, 0.1, 0, 0.1], objectName: "parameter table",
  });
}
T(s, "Grey: defaults and search ranges. Red: within 5% (log) of the ×4 upper limit. Final = best at the most recent generation (×4 found at gen 170, ×10 at gen 169); all other parameters stay at model defaults.",
  { x: M, y: 6.1, w: W - 2 * M, h: 0.6, fontSize: 12, color: C.accent4, margin: 0 });
s.addNotes("The two ×4 points are close in every parameter; the main moves are a weaker AVA drive (3.83 to 3.13 pA) and a slightly weaker AVB drive. The ×10 generation-200 point is a different regime: about 8 times stronger excitation, a weak AVB drive and a steep recovery slope.");

// 6. Speed vs cost (native bar chart)
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Results" });
s.addText("At the top, crawling speed does not follow the fictive cost", { placeholder: "title" });
const pts = ["×4 gen 100 · J 1.32", "×4 gen 300 (final) · J 1.04", "×10 gen 100 · J 1.82", "×10 gen 200 (final) · J 1.77"];
s.addChart(pres.charts.BAR, [
  { name: "Forward (AVB)", labels: pts, values: [0.076, 0.025, 0.012, -0.006] },
  { name: "Backward (AVA)", labels: pts, values: [0.079, 0.045, 0.098, 0.015] },
], {
  x: M, y: 1.5, w: 8.2, h: 5.3, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent1, HEX.accent2],
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.000", dataLabelFontSize: 11, dataLabelFontFace: "+mn-lt", dataLabelColor: C.text2,
  valAxisTitle: "Speed in commanded direction (body lengths/s)", showValAxisTitle: true, valAxisTitleFontSize: 12, valAxisTitleFontFace: "+mn-lt", valAxisTitleColor: C.text2,
  valAxisMinVal: -0.02, valAxisMaxVal: 0.12, valAxisLabelFormatCode: "0.00",
  catAxisLabelColor: C.text2, valAxisLabelColor: C.text2, catAxisLabelFontFace: "+mn-lt", valAxisLabelFontFace: "+mn-lt", catAxisLabelFontSize: 11, valAxisLabelFontSize: 11,
  valGridLine: { color: HEX.lt2, size: 0.75 }, catGridLine: { style: "none" },
  showLegend: true, legendPos: "t", legendFontFace: "+mn-lt", legendFontSize: 12, legendColor: C.text2, objectName: "speed chart",
});
card(s, 9.2, 1.6, 3.53, 5.1, "speed commentary");
T(s, [
  { text: "Same wave, slower worm", options: { bold: true, color: C.text2, breakLine: true } },
  { text: "The ×4 final point has nearly the gen-100 point's wave span, but crawls forward 3× slower.", options: { breakLine: true } },
  { text: " ", options: { breakLine: true } },
  { text: "Worst cost, fastest backward", options: { bold: true, color: C.text2, breakLine: true } },
  { text: "The ×10 generation-100 point backs up fastest of all. Across the earlier top 10 the agreement was r ≈ −0.8." },
], { x: 9.45, y: 1.85, w: 3.05, h: 4.7, fontSize: 15, margin: 0 });
s.addNotes("One rest start per point, head and tail held (B). The real worm crawls at roughly 0.26 body lengths per second.");

// 6b. Even-weight check (results/weights_check_2026-11-30: rescore.py, body_points.py)
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Results" });
s.addText("Even weights change the leader, not the crawling", { placeholder: "title" });
{
  const H = (t, o = {}) => ({ text: t, options: { bold: true, color: C.text2, fill: { color: C.background2 }, align: "right", ...o } });
  const N = (t, o = {}) => ({ text: t, options: { align: "right", ...o } });
  const BEST = { bold: true, color: C.accent1 };
  const rows = [
    ["×4 gen 100", "1.324", "1.443", "44 → 69", "+0.48", ["0.076", BEST], "−0.68", ["0.079", BEST]],
    ["×4 gen 300 (final)", "1.042", "1.132", "0 → 4", "+0.51", "0.025", "−0.66", "0.045"],
    ["×4 even-weight best (gen 116)", "1.170", "1.030", "8 → 0", "+0.60", ["−0.066", { color: C.accent5 }], "−1.37", "0.016"],
    ["×4 even-weight 2nd (gen 280)", "1.145", "1.044", "2 → 1", "+0.85", "0.003", "−0.90", "0.054"],
    ["×10 gen 200 (final)", "1.770", "2.055", "0 → 484", "−0.09", "−0.006", "−0.66", "0.015"],
    ["×10 gen 100 = even-weight best", "1.818", "1.851", "1 → 0", "+0.04", "0.012", "−0.41", ["0.098", BEST]],
  ];
  const head = [H("Point", { align: "left" }), H("J, search weights"), H("J, even weights"), H("Rank: search → even"),
    H("AVB P/A", { color: C.accent1 }), H("AVB speed", { color: C.accent1 }), H("AVA P/A", { color: C.accent2 }), H("AVA speed", { color: C.accent2 })];
  const body = rows.map((r) => r.map((v, j) => { const [t, o] = Array.isArray(v) ? v : [v, {}]; return j === 0 ? { text: t, options: { bold: true } } : N(t, o); }));
  s.addTable([head, ...body], {
    x: M, y: 1.5, w: W - 2 * M, colW: [3.0, 1.3, 1.3, 1.6, 1.15, 1.25, 1.15, 1.18], fontSize: 14, fontFace: THEME.bodyFontFace, color: C.text1,
    border: { type: "solid", pt: 0.75, color: HEX.accent6 }, rowH: 0.5, valign: "middle", margin: [0, 0.1, 0, 0.1], objectName: "even weight table",
  });
}
T(s, [
  { text: "Across the 7,100 candidates with no failed run, the two weightings rank alike (rank correlation 0.98 in each search); at the top they do not. ", options: { breakLine: false } },
  { text: "The even-weight ×4 leader has a head-first wave yet backs up under AVB. The best crawler, ×4 gen 100, ranks 69th under even weights." },
], { x: M, y: 5.2, w: W - 2 * M, h: 0.8, fontSize: 15, margin: 0 });
T(s, "Search weights (1, 1, 0.5, 0.5, 5): working defaults, not tuned. Re-scored from the stored metrics (no new simulations); ranks among all candidates of that run. Speeds: L/s in the commanded direction, rest start, head and tail held.",
  { x: M, y: 6.1, w: W - 2 * M, h: 0.6, fontSize: 12, color: C.accent4, margin: 0 });
s.addNotes("Even weights only re-rank points the searches already visited; a search run under even weights could go elsewhere. The even-weight leader's backward crawl under the forward command, despite a head-first wave, is one start and unexplained.");

// 7. Muscle wave beside the body path, one slide per command
const kymoSlide = (title, file, alt, read, stand, notes) => {
  const sl = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Results" });
  sl.addText(title, { placeholder: "title" });
  sl.addImage({ path: path.join(HERE, file), x: M, y: 1.35, w: 7.6, h: 5.45, altText: alt, objectName: "kymogram and path figure" });
  card(sl, 8.55, 1.6, 4.18, 5.1, "figure commentary");
  T(sl, [
    { text: "How to read it", options: { bold: true, color: C.text2, breakLine: true } },
    { text: read, options: { breakLine: true } },
    { text: " ", options: { breakLine: true } },
    { text: "What stands out", options: { bold: true, color: C.text2, breakLine: true } },
    { text: stand },
  ], { x: 8.8, y: 1.85, w: 3.7, h: 4.7, fontSize: 14, margin: 0 });
  sl.addNotes(notes);
};
const READ = "Left: dorsal minus ventral voltage at the 18 muscle positions, head at top, red = dorsal; the full 20 s scored window. Right: the body over the same 20 s, every 2 s, red dot = head, blue = centre of mass.";
kymoSlide("Forward (AVB): the evenly slanted wave crawls best", "kymo_paths_AVB.png",
  "Forward command: kymograms beside body paths for four points", READ + " A head-to-tail wave slants down to the right.",
  "J 1.32: even slant, crawls 0.076 L/s. J 1.04: front half in step, lag piles up behind 0.6 L; 0.025 L/s and curving. ×10 gen 100: vertical stripes, the body flaps in place. ×10 final: three 44 mV bursts about 9 s apart, nearly quiet between; barely moves.",
  "Rest start for both halves of each row; the path panels use their own axis ranges. The kymogram is the raw signal the body receives. The ×10 final point bursts roughly every 9 s, yet the score reports 0.21 Hz for it: the frequency measure may be reading a harmonic; not yet checked.");
kymoSlide("Backward (AVA): the cleanest wave is the fastest", "kymo_paths_AVA.png",
  "Backward command: kymograms beside body paths for four points", READ + " A tail-to-head wave slants up to the right.",
  "×10 point: clean tail-to-head stripes, 0.098 L/s, straightest path, despite the worst cost. The ×4 points: muscles within a segment disagree (blocky rows) and crawl slower. ×10 final: fast 0.80 Hz rhythm, 0.015 L/s, the body writhes in place.",
  "Mean dorsal minus ventral is small, at most about 3 mV against swings of 10 to 18 mV, so a steady bend offset is unlikely to explain the turning; not tested in the rod.");

// 7b. One solution in depth: x4 gen 100 (results/gen100_indepth_2026-12-01, results/movies_2026-12-01; copies in indepth/)
pres.addSection({ title: "In depth" });
const IN = (f) => path.join(HERE, "indepth", f);
const fit = (sl, f, px, x, y, w, h, alt, name) => { // contain px = [width, height] in the box, centred
  const r = Math.min(w / px[0], h / px[1]), iw = px[0] * r, ih = px[1] * r;
  sl.addImage({ path: IN(f), x: x + (w - iw) / 2, y: y + (h - ih) / 2, w: iw, h: ih, altText: alt, objectName: name });
};
const textCard = (sl, x, y, w, h, head, body, name) => {
  card(sl, x, y, w, h, name);
  T(sl, [{ text: head, options: { bold: true, color: C.text2, breakLine: true } }, { text: body }], { x: x + 0.25, y: y + 0.2, w: w - 0.5, h: h - 0.35, fontSize: 14, margin: 0 });
};
s = pres.addSlide({ masterName: "DARK", sectionTitle: "In depth" });
s.addText("One solution in depth", { placeholder: "title" });
s.addText("The ×4 gen-100 point: our best crawler (+0.076 L/s forward, +0.079 L/s backward)", { placeholder: "body" });

s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "In depth" });
s.addText("Each command recruits its own motor neurons", { placeholder: "title" });
fit(s, "portrait_heatmap.png", [1499, 1099], M, 1.3, 7.6, 5.6, "Voltage of all 102 cells over 20 s under each command", "portrait figure");
card(s, 8.55, 1.6, 4.18, 5.1, "figure commentary");
T(s, [
  { text: "How to read it", options: { bold: true, color: C.text2, breakLine: true } },
  { text: "Every cell's voltage over the 20 s scored window, rest start. Rows grouped by class, head to tail within each class; yellow = above threshold.", options: { breakLine: true } },
  { text: " ", options: { breakLine: true } },
  { text: "What stands out", options: { bold: true, color: C.text2, breakLine: true } },
  { text: "Forward: AS, DA, DB, DD, VD and VB fire; VA stays below threshold. Backward: AS, DA, DD and VA fire; VB is silent and DB fires only in the head. In each segment the dorsal group fires, then the ventral group half a cycle later. The same cells are active from all 21 starting states." },
], { x: 8.8, y: 1.85, w: 3.7, h: 4.7, fontSize: 14, margin: 0 });
s.addNotes("Network only (no body). Muscles swing 5-10 mV, so they look flat; their dorsal-minus-ventral difference drives the body.");

s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "In depth" });
s.addText("Forward runs sometimes slip out of lock", { placeholder: "title" });
fit(s, "starts.png", [1355, 602], M, 1.25, W - 2 * M, 3.75, "Wave span against frequency for 21 starting states per command, coloured by body speed", "starts figure");
textCard(s, M, 5.15, 5.95, 1.7, "21 starting states per command",
  "Forward: 12 head-first (crawl 0 to +0.07 L/s), 4 apparently tail-first (back up about 0.02 L/s), 2 with no wave, 3 flagged. Backward: all 20 valid starts tail-first, mostly +0.06 to +0.09 L/s.", "starts card 1");
textCard(s, M + 6.17, 5.15, 5.95, 1.7, "The forward \"tail-first\" runs are segments slipping",
  "Middle and tail segments run faster and gain 1–2 cycles on the head in 20 s; the score reads that as a backward wave because it has no locking check yet. Rest is stable: three tiny nudges give the same result.", "starts card 2");
s.addNotes("Network for the span and frequency; body (simple-worm, agar, ends held) for the colour, one body run per start.");

s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "In depth" });
s.addText("The wave comes from two diagonal gap junctions", { placeholder: "title" });
fit(s, "wave_simple.png", [2185, 911], M, 1.2, W - 2 * M, 4.95, "Links between neighbouring segments and the effect of cutting them on the wave", "wave source figure");
T(s, [
  { text: "Rhythm: ", options: { bold: true, color: C.accent1 } },
  { text: "cut every link between segments and each segment still oscillates on its own (0.40–0.45 Hz), with any one class removed too.  " },
  { text: "Wave: ", options: { bold: true, color: C.accent1 } },
  { text: "backward uses the diagonal gap junctions alone; forward also needs the head-to-tail chemical excitation to keep the segments locked." },
], { x: M, y: 6.25, w: W - 2 * M, h: 0.7, fontSize: 14, margin: 0 });
s.addNotes("Network only for the spans; body speed at the rest start. The six segments are identical; links between segments join neighbours only. Without gap junctions between segments, the chemical links alone give a locked tail-first forward wave (-0.066 L/s).");

s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "In depth" });
s.addText("Forward crawling sits on a knife-edge; backward is sturdy", { placeholder: "title" });
fit(s, "sensitivity_simple.png", [2133, 746], M, 1.25, W - 2 * M, 4.3, "Body speed when each parameter is changed by -50 to +50 percent", "sensitivity figure");
textCard(s, M, 5.7, 3.9, 1.2, "Forward", "±10% of excitation, forward drive or recovery strength makes it back up.", "sensitivity card 1");
textCard(s, M + 4.1, 5.7, 3.9, 1.2, "Backward", "Survives ±10% of every parameter; most hold at ±25%.", "sensitivity card 2");
textCard(s, M + 8.2, 5.7, 3.93, 1.2, "A lead", "Weaker gap junctions between segments, or slower recovery, keep forward crawling from 5 of 6 starts.", "sensitivity card 3");
s.addNotes("One parameter at a time, all others at the solution; rest start. Body speed in the commanded direction. Grey = the run failed a fictive check.");

s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "In depth" });
s.addText("The body, driven by this solution", { placeholder: "title" });
const b64 = (f) => "data:image/png;base64," + fs.readFileSync(IN(f)).toString("base64");
[["AVB", "Forward (AVB): about 1.5 body lengths head-first in 20 s (+0.076 L/s); the bending sits mostly near the tail", 1050 / 608],
 ["AVA", "Backward (AVA): tail-first, +0.079 L/s", 1050 / 680]].forEach(([c, cap, ar], i) => {
  const x = M + i * 6.17, w = 5.95, h = w / ar;
  s.addMedia({ type: "video", path: IN(`gen100_${c}_rest.mp4`), cover: b64(`cover_${c}.png`), x, y: 1.4 + (3.9 - h) / 2, w, h, objectName: `${c} body movie` });
  T(s, cap, { x, y: 5.45, w, h: 0.8, fontSize: 14, margin: 0 });
});
T(s, "simple-worm rod, agar drag (K = 10), ends held, rest start, real time. Red dot = head; blue = centre-of-mass path.", { x: M, y: 6.4, w: W - 2 * M, h: 0.4, fontSize: 12, color: C.accent4, margin: 0 });
s.addNotes("Body time unit assumed 1 s. Muscle activation is the raw dorsal-minus-ventral voltage, scaled to a fixed peak curvature.");

// 8. Decisions
pres.addSection({ title: "Next" });
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Next" });
s.addText("What this says about our approach", { placeholder: "title" });
const dec = [
  ["Score ≠ crawling", "Better fictive scores did not give better crawling; the newest best score backs up in the body"],
  ["The score cannot see locking", "Segments slipping apart can read as a wave in the wrong direction"],
  ["Waveform matters to the body", "With six segments, a lopsided muscle signal at a worm-like span pushes the body the wrong way"],
  ["One solution so far", "Everything in depth rests on one point; the span target may not translate directly to six segments"],
];
dec.forEach(([h, d], i) => {
  const x = M + (i % 2) * 6.17, y = 1.7 + Math.floor(i / 2) * 2.5, w = 5.87;
  card(s, x, y, w, 2.2, `approach card ${i + 1}`);
  dot(s, x + 0.3, y + 0.3, i + 1, C.accent2, `approach marker ${i + 1}`);
  T(s, h, { x: x + 1.0, y: y + 0.3, w: w - 1.3, h: 0.5, fontSize: 18, bold: true, color: C.text2, margin: 0, valign: "middle" });
  T(s, d, { x: x + 1.0, y: y + 0.9, w: w - 1.3, h: 1.1, fontSize: 15, margin: 0 });
});
s.addNotes("These are the reasons for a reassessment rather than another search round.");

// 9. Caveats
s = pres.addSlide({ masterName: "LIGHT", sectionTitle: "Next" });
s.addText("Options for going forward: your input", { placeholder: "title" });
const cav = [
  ["A. Fix the score, then search again", "Add a locking check and a waveform check"],
  ["B. Put the body in the loop", "Search on crawling directly; ends held, or head at zero?"],
  ["C. Search around the good solution", "Weaker gap junctions between segments, slower recovery"],
  ["D. A standard battery of tests", "Run on every solution we find: which tests belong in it?"],
  ["E. Model questions", "Is the worm's span band right for six segments? Proprioception? Muscle activation?"],
  ["Which order?", "And any data or constraints we should use"],
];
cav.forEach(([h, d], i) => {
  const x = M + (i % 2) * 6.17, y = 1.55 + Math.floor(i / 2) * 1.75;
  dot(s, x, y + 0.05, String.fromCharCode(65 + i).replace("F", "?"), i < 5 ? C.accent1 : C.accent2, `option marker ${i + 1}`);
  T(s, h, { x: x + 0.8, y, w: 5.1, h: 0.45, fontSize: 18, bold: true, color: C.text2, margin: 0 });
  T(s, d, { x: x + 0.8, y: y + 0.5, w: 5.1, h: 0.9, fontSize: 15, margin: 0 });
});
s.addNotes("Open discussion. Nothing here is decided.");

(async () => {
  await pres.writeFile({ fileName: OUT });
  // Missing chart points (×10 after its last generation) are written as empty <c:v/>; drop them so they plot as gaps.
  const zip = await JSZip.loadAsync(fs.readFileSync(OUT));
  for (const f of Object.keys(zip.files).filter((f) => /charts\/chart\d+\.xml$/.test(f))) {
    zip.file(f, (await zip.file(f).async("string")).replace(/<c:pt idx="\d+"><c:v><\/c:v><\/c:pt>/g, ""));
  }
  fs.writeFileSync(OUT, await zip.generateAsync({ type: "nodebuffer", compression: "DEFLATE" }));
  await applyTheme(OUT, THEME);
  console.log("wrote", OUT);
})();
