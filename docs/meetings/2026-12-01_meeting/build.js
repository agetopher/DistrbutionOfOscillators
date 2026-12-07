const path = require("path");
const fs = require("fs");
const pptxgen = require("pptxgenjs");
const JSZip = require("jszip");
const { applyTheme } = require(process.argv[2]);
const HERE = __dirname;
const OUT = path.join(HERE, "..", "2026-12-01_reassessment.pptx");

const THEME = {
  name: "DoO Agar", headFontFace: "Cambria", bodyFontFace: "Calibri",
  colors: { dk1: "1A1A1A", lt1: "FFFFFF", dk2: "16323F", lt2: "EEF3F2", accent1: "1B7A8C", accent2: "D9822B",
            accent3: "6B8F71", accent4: "8A9BA8", accent5: "B5473A", accent6: "C9D6D3", hlink: "1B7A8C", folHlink: "6B8F71" },
};
const HEX = THEME.colors;

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "DoO: where we are and how to go forward";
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
    { text: { text: "DoO · reassessment · 1 Dec 2026", options: { x: M, y: 7.0, w: 6, h: 0.3, fontSize: 10, color: C.accent4, margin: 0 } } },
  ],
  slideNumber: { x: W - M - 0.6, y: 7.0, w: 0.6, h: 0.3, fontSize: 10, color: C.accent4, align: "right" },
});

const T = (s, text, o) => s.addText(text, { isTextBox: true, fontSize: 14, color: C.text1, valign: "top", ...o });
const card = (s, x, y, w, h, name) => s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, rectRadius: 0.12, fill: { color: C.background2 }, line: { color: C.background2 }, objectName: name });
const dot = (s, x, y, n, col, name) => {
  s.addShape(pres.shapes.OVAL, { x, y, w: 0.5, h: 0.5, fill: { color: col }, line: { color: col }, objectName: name });
  T(s, String(n), { x, y, w: 0.5, h: 0.5, fontSize: 16, bold: true, color: C.background1, align: "center", valign: "middle", margin: 0 });
};

const IN = (f) => path.join(HERE, "..", "2026-11-10_deck", "indepth", f);
const fit = (sl, f, px, x, y, w, h, alt, name) => {
  const r = Math.min(w / px[0], h / px[1]), iw = px[0] * r, ih = px[1] * r;
  sl.addImage({ path: IN(f), x: x + (w - iw) / 2, y: y + (h - ih) / 2, w: iw, h: ih, altText: alt, objectName: name });
};
const cards = (sl, items, top, rowH, col) => items.forEach(([h, d], i) => {
  const x = M + (i % 2) * 6.17, y = top + Math.floor(i / 2) * rowH, w = 5.87;
  card(sl, x, y, w, rowH - 0.25, `card ${i + 1}`);
  dot(sl, x + 0.3, y + 0.3, typeof col === "function" ? col(i) : i + 1, C.accent2, `marker ${i + 1}`);
  T(sl, h, { x: x + 1.0, y: y + 0.28, w: w - 1.3, h: 0.5, fontSize: 18, bold: true, color: C.text2, margin: 0, valign: "middle" });
  T(sl, d, { x: x + 1.0, y: y + 0.85, w: w - 1.3, h: rowH - 1.2, fontSize: 15, margin: 0 });
});
let s;
// 1
s = pres.addSlide({ masterName: "DARK" });
s.addText("Where we are, and how to go forward", { placeholder: "title" });
s.addText("A reassessment of the HPC search and what one good solution taught us", { placeholder: "body" });
// 2
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("The question, and what we built", { placeholder: "title" });
T(s, "Can the ventral cord alone make the crawling pattern: dorsal and ventral alternating, with a wave running head → tail (forward) or tail → head (backward)?",
  { x: M, y: 1.35, w: W - 2 * M, h: 0.8, fontSize: 18, margin: 0 });
cards(s, [["Model", "Six identical segments of motor neurons and muscles, wired from the connectome; AVB or AVA as an input current"],
  ["Score", "How worm-like the muscle output is: span, dorsal–ventral alternation, frequency, smoothness of the wave"],
  ["Search", "Differential evolution on the HPC over 7 parameters (synapse and gap strengths, drives, recovery current)"],
  ["Body", "The muscle output drives a simulated worm body on agar: does it actually crawl?"]], 2.35, 2.25);
// 3
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("A better score did not mean better crawling", { placeholder: "title" });
const rows = [["Point", "Fictive score J (lower = better)", "Forward crawl (L/s)", "Backward crawl (L/s)"],
  ["×4 search, generation 100", "1.32", "+0.076", "+0.079"],
  ["×4 search, final", "1.04", "+0.025", "+0.045"],
  ["Equal-weight ×10 search, best", "0.26 (best yet)*", "+0.007 (backs up from a worm-like start)", "+0.012"]];
s.addTable(rows.map((r, i) => r.map((c) => ({ text: c, options: { bold: i === 0, color: i === 0 ? C.background1 : C.text1, fill: { color: i === 0 ? C.text2 : (i === 1 ? C.background2 : C.background1) } } }))),
  { x: M, y: 1.6, w: W - 2 * M, colW: [3.6, 2.9, 3.0, 2.63], fontSize: 16, rowH: 0.7, margin: [0, 0.1, 0, 0.1], valign: "middle", border: { type: "solid", color: C.accent6, pt: 1 } });
T(s, "Our best crawler is an early point, not the best-scoring one. *Scored with equal weights; the first two with the original weights. Body: simulated worm on agar, rest start.",
  { x: M, y: 5.0, w: W - 2 * M, h: 1.0, fontSize: 15, margin: 0 });
// 4
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("The ×4 final solution: a local rhythm, coupled into a wave", { placeholder: "title" });
fit(s, "wave_simple_gen300.png", [2185, 911], M, 1.2, W - 2 * M, 4.95, "Links between neighbouring segments and the effect of cutting them", "wave figure");
T(s, "×4 final point. Each segment oscillates on its own; the gap junctions between segments, chiefly the diagonal VB–DB link, turn the local rhythms into a wave in both directions. Chemical links between segments are not needed here. From rest, the forward segments drift slowly apart.",
  { x: M, y: 6.25, w: W - 2 * M, h: 0.7, fontSize: 14, margin: 0 });
// 5
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Forward is fragile; backward is sturdy", { placeholder: "title" });
fit(s, "sensitivity_simple_gen300.png", [2133, 746], M, 1.25, W - 2 * M, 4.4, "Body speed when each parameter changes by -50 to +50 percent", "sensitivity figure");
T(s, "×4 final point. A 10% change to excitation, or 10% less forward drive, reverses forward crawling. Backward survives 10% changes to every parameter. Slightly weaker inhibition or stronger gap junctions speed forward crawling up.",
  { x: M, y: 5.85, w: W - 2 * M, h: 0.9, fontSize: 15, margin: 0 });
// 6
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("The body, driven by the ×4 final solution", { placeholder: "title" });
const b64 = (f) => "data:image/png;base64," + fs.readFileSync(IN(f)).toString("base64");
[["AVB", "Forward: head-first, +0.025 L/s (about 0.5 body lengths in 20 s)", 1050 / 758], ["AVA", "Backward: tail-first, +0.045 L/s", 1050 / 606]].forEach(([c, cap, ar], i) => {
  const x = M + i * 6.17, w = 5.95, h = w / ar;
  s.addMedia({ type: "video", path: IN(`gen300_${c}_rest.mp4`), cover: b64(`cover300_${c}.png`), x, y: 1.4 + (3.9 - h) / 2, w, h, objectName: `${c} movie` });
  T(s, cap, { x, y: 5.45, w, h: 0.6, fontSize: 16, margin: 0 });
});
T(s, "Simulated worm on agar, real time. Red dot = head; blue = path of the centre of mass.", { x: M, y: 6.3, w: W - 2 * M, h: 0.4, fontSize: 12, color: C.accent4, margin: 0 });
// 7
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("What this says about our approach", { placeholder: "title" });
cards(s, [["Score ≠ crawling", "Better fictive scores did not give better crawling; the newest best score backs up in the body"],
  ["The score cannot see locking", "Segments slipping apart can read as a wave in the wrong direction"],
  ["Waveform matters to the body", "With six segments, a lopsided muscle signal at a worm-like span pushes the body the wrong way"],
  ["One solution so far", "Everything in depth rests on one point; the worm's span target may not translate directly to six segments"]], 1.6, 2.5);
// 8
s = pres.addSlide({ masterName: "LIGHT" });
s.addText("Options for going forward: your input", { placeholder: "title" });
cards(s, [["Fix the score, then search again", "Add a locking check and a waveform check"],
  ["Put the body in the loop", "Search on crawling directly; ends held, or head at zero?"],
  ["Search around the good solution", "Weaker gap junctions between segments, slower recovery"],
  ["A standard battery of tests", "Run on every solution we find: which tests belong in it?"],
  ["Model questions", "Is the worm's span band right for six segments? Proprioception? Muscle activation?"],
  ["Which order?", "And any data or constraints we should use"]], 1.45, 1.85, (i) => "ABCDE?"[i]);
(async () => { await pres.writeFile({ fileName: OUT }); await applyTheme(OUT, THEME); console.log("wrote", OUT); })();
