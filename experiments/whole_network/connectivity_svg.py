"""Draw the six-segment connectivity as one SVG: body + one intersegment boundary (top), one segment (bottom).

Reads the three 102x102 matrices (row = post, col = pre) and CellsClassification.dat, checks that every
boundary and every segment repeats segment 0 / boundary 2|3, and writes media/connectivity_map.svg.

    python experiments/whole_network/connectivity_svg.py [--out media/connectivity_map.svg]
"""

import argparse
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
SEG = 17
NAMES = {1: "AS", 2: "DA", 3: "DB", 4: "DD", 5: "VD", 6: "VB", 7: "VA", 8: "Dm", 9: "Vm"}
FILL = {"AS": "#cfe3f7", "DA": "#cfe3f7", "DB": "#cfe3f7", "VB": "#cfe3f7", "VA": "#cfe3f7",
        "DD": "#f6d3d0", "VD": "#f6d3d0", "Dm": "#e4e4e4", "Vm": "#e4e4e4"}
COL = {"exc": "#2f7d32", "inh": "#c62828", "gap": "#6a3fa0", "bwd": "#d07a12"}


def load():
    E = np.loadtxt(DATA / "ConnectivityMatrix_SixSegments_ExcitatorySynapses.txt", delimiter=",")
    I = np.loadtxt(DATA / "ConnectivityMatrix_SixSegments_InhibitorySynapses.txt", delimiter=",")
    G = np.loadtxt(DATA / "ConnectivityMatrix_SixSegments_GapJunctions.txt", delimiter=",")
    c = np.loadtxt(DATA / "CellsClassification.dat").astype(int)
    return E, I, G, c


def edges(M, pre_seg, post_seg):
    """(pre_local, post_local, weight) for pre in pre_seg, post in post_seg."""
    out = []
    for post in range(post_seg * SEG, (post_seg + 1) * SEG):
        for pre in range(pre_seg * SEG, (pre_seg + 1) * SEG):
            if M[post, pre]:
                out.append((pre % SEG, post % SEG, float(M[post, pre])))
    return sorted(out)


def check_repeats(E, I, G, n_seg):
    for M in (E, I, G):
        ref = edges(M, 0, 0)
        assert all(edges(M, s, s) == ref for s in range(n_seg)), "segments differ"
        fw, bw = edges(M, 0, 1), edges(M, 1, 0)
        assert all(edges(M, s, s + 1) == fw and edges(M, s + 1, s) == bw for s in range(n_seg - 1)), "boundaries differ"
        assert not any(edges(M, s, t) for s in range(n_seg) for t in range(n_seg) if abs(s - t) > 1), "non-adjacent"


class Svg:
    def __init__(self, w, h):
        self.w, self.h, self.parts = w, h, []

    def add(self, s):
        self.parts.append(s)

    def text(self, x, y, s, size=12, anchor="middle", weight="normal", fill="#222", style=""):
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" '
                 f'font-weight="{weight}" fill="{fill}" {style}>{s}</text>')

    def node(self, x, y, label, kind, r=17):
        self.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{FILL[kind]}" stroke="#555" stroke-width="1"/>')
        self.text(x, y + 4, label, size=10, weight="bold")

    def edge(self, p, q, kind, r=18, bend=0.0, width=1.6, opacity=0.85):
        (x1, y1), (x2, y2) = p, q
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy) or 1
        cx, cy = mx - dy / L * bend * L, my + dx / L * bend * L  # control point
        # shorten both ends by r along the tangent
        def trim(ax, ay, bx, by):
            d = math.hypot(bx - ax, by - ay) or 1
            return ax + (bx - ax) / d * r, ay + (by - ay) / d * r
        sx, sy = trim(x1, y1, cx, cy)
        ex, ey = trim(x2, y2, cx, cy)
        color = COL[kind]
        dash = ' stroke-dasharray="5 3"' if kind == "gap" else ""
        marker = {"exc": "url(#arrE)", "bwd": "url(#arrB)", "inh": "url(#barI)", "gap": "none"}[kind]
        self.add(f'<path d="M{sx:.1f},{sy:.1f} Q{cx:.1f},{cy:.1f} {ex:.1f},{ey:.1f}" fill="none" stroke="{color}" '
                 f'stroke-width="{width}" stroke-opacity="{opacity}"{dash} marker-end="{marker}"/>')

    def render(self):
        defs = f'''<defs>
  <marker id="arrE" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{COL['exc']}"/></marker>
  <marker id="arrB" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{COL['bwd']}"/></marker>
  <marker id="barI" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto"><rect x="6" y="0" width="3" height="10" fill="{COL['inh']}"/></marker>
</defs>'''
        return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" width="{self.w}" height="{self.h}" '
                f'font-family="Helvetica, Arial, sans-serif">\n{defs}\n<rect width="100%" height="100%" fill="#ffffff"/>\n'
                + "\n".join(self.parts) + "\n</svg>\n")


def legend(svg, x, y, items):
    for i, (kind, label) in enumerate(items):
        yy = y + 18 * i
        dash = ' stroke-dasharray="5 3"' if kind == "gap" else ""
        m = {"exc": "url(#arrE)", "bwd": "url(#arrB)", "inh": "url(#barI)", "gap": "none"}[kind]
        svg.add(f'<line x1="{x}" y1="{yy}" x2="{x + 34}" y2="{yy}" stroke="{COL[kind]}" stroke-width="2"{dash} marker-end="{m}"/>')
        svg.text(x + 42, yy + 4, label, size=11, anchor="start")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "media" / "connectivity_map.svg")
    a = p.parse_args(argv)
    E, I, G, c = load()
    n_seg = c.size // SEG
    check_repeats(E, I, G, n_seg)
    lab = {i: f"{i} {NAMES[c[i]]}" for i in range(SEG)}
    kind = {i: NAMES[c[i]] for i in range(SEG)}

    W = 1120
    svg = Svg(W, 1250)
    # ---------------- top: body strip ----------------
    svg.text(W / 2, 30, "Six-segment network: connections down the body", size=18, weight="bold")
    svg.text(W / 2, 50, f"{n_seg} identical 17-cell segments; every boundary carries the same connections; nothing skips a segment",
             size=12, fill="#555")
    bx0, bw, gapw, by = 50, 118, 62, 70
    fwE, bwE = edges(E, 0, 1), edges(E, 1, 0)
    gj = [(a_, b_) for a_, b_, _ in edges(G, 0, 1)]  # pre in s, post in s+1 (symmetric matrix)
    for s in range(n_seg):
        x = bx0 + s * (bw + gapw)
        svg.add(f'<rect x="{x}" y="{by}" width="{bw}" height="44" rx="10" fill="#f3f6fa" stroke="#7a8aa0"/>')
        svg.text(x + bw / 2, by + 20, f"Segment {s}", size=13, weight="bold")
        svg.text(x + bw / 2, by + 36, "head" if s == 0 else ("tail" if s == n_seg - 1 else ""), size=11, fill="#666")
        if s < n_seg - 1:
            gx = x + bw
            svg.add(f'<line x1="{gx + 4}" y1="{by + 14}" x2="{gx + gapw - 4}" y2="{by + 14}" stroke="{COL["exc"]}" stroke-width="2" marker-end="url(#arrE)"/>')
            svg.add(f'<line x1="{gx + gapw - 4}" y1="{by + 30}" x2="{gx + 4}" y2="{by + 30}" stroke="{COL["bwd"]}" stroke-width="2" marker-end="url(#arrB)"/>')
            svg.text(gx + gapw / 2, by + 10, f"{len(fwE)} exc", size=9, fill=COL["exc"])
            svg.text(gx + gapw / 2, by + 44, f"{len(bwE)} exc", size=9, fill=COL["bwd"])
            svg.text(gx + gapw / 2, by + 58, f"{len(gj)} gap", size=9, fill=COL["gap"])
    svg.text(W / 2, by + 80, "0 inhibitory synapses cross a boundary; all weights are 1 (scaled by G_syne, G_syni, G_gap)",
             size=11, fill="#555")

    # ---------------- top: one boundary, zoomed ----------------
    ztop = 200
    svg.text(W / 2, ztop, "One boundary: segment s (anterior) ↔ segment s+1 (posterior)", size=15, weight="bold")
    rows = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 13]
    xa, xb, y0, dy = 360, 760, ztop + 40, 30
    ya = {cell: y0 + i * dy for i, cell in enumerate(rows)}
    svg.text(xa, y0 - 18, "segment s", size=12, weight="bold")
    svg.text(xb, y0 - 18, "segment s+1", size=12, weight="bold")
    for cell in rows:
        svg.node(xa, ya[cell], lab[cell], kind[cell], r=15)
        svg.node(xb, ya[cell], lab[cell], kind[cell], r=15)
    for a_, b_ in gj:
        svg.edge((xa, ya[a_]), (xb, ya[b_]), "gap", r=16, width=1.8)
    for pre, post, _ in fwE:
        svg.edge((xa, ya[pre]), (xb, ya[post]), "exc", r=16, bend=0.06, width=2)
    for pre, post, _ in bwE:
        svg.edge((xb, ya[pre]), (xa, ya[post]), "bwd", r=16, bend=0.06, width=2)
    legend(svg, 860, ztop + 60, [("exc", "excitatory, s → s+1 (toward tail)"), ("bwd", "excitatory, s+1 → s (toward head)"),
                                 ("gap", "gap junction (symmetric)")])
    ny = ztop + 150
    notes = ["Olivares 2021's three coordinating gap junctions:",
             "  VB–DB  present (8-VB in s ↔ 3-DB in s+1)",
             "  AS–VA  present (0/1-AS in s ↔ 9/10-VA in s+1)",
             "  DA–AS  absent between segments (within only)",
             "Every gap junction is symmetric, so coupling has",
             "no built-in direction; chemical synapses are 3 + 3."]
    for i, t in enumerate(notes):
        svg.text(860, ny + 16 * i, t, size=10.5, anchor="start", fill="#333")
    svg.text(130, ztop + 60, "Only cells with a cross-boundary", size=10.5, anchor="middle", fill="#555")
    svg.text(130, ztop + 75, "connection are drawn; muscles", size=10.5, anchor="middle", fill="#555")
    svg.text(130, ztop + 90, "11–12 and 14–16 have none.", size=10.5, anchor="middle", fill="#555")

    # ---------------- bottom: one segment ----------------
    stop = 640
    svg.add(f'<line x1="40" y1="{stop - 30}" x2="{W - 40}" y2="{stop - 30}" stroke="#ccc"/>')
    svg.text(W / 2, stop, "Inside one segment (identical in all six)", size=15, weight="bold")
    iE, iI, iG = edges(E, 0, 0), edges(I, 0, 0), edges(G, 0, 0)
    svg.text(W / 2, stop + 20, f"{len(iE)} excitatory, {len(iI)} inhibitory, {len([e for e in iG if e[0] < e[1]])} gap junctions",
             size=12, fill="#555")
    rowsY = {"Dm": stop + 80, "dors": stop + 210, "vent": stop + 390, "Vm": stop + 520}
    layout = {}
    for i, cell in enumerate([11, 12, 13]):
        layout[cell] = (330 + 230 * i, rowsY["Dm"])
    for i, cell in enumerate([0, 1, 2, 3, 4]):
        layout[cell] = (190 + 185 * i, rowsY["dors"])
    for i, cell in enumerate([5, 6, 7, 8, 9, 10]):
        layout[cell] = (140 + 168 * i, rowsY["vent"])
    for i, cell in enumerate([14, 15, 16]):
        layout[cell] = (330 + 230 * i, rowsY["Vm"])
    svg.text(40, rowsY["Dm"] + 4, "dorsal muscle", size=11, anchor="start", fill="#666")
    svg.text(40, rowsY["dors"] + 4, "dorsal MNs", size=11, anchor="start", fill="#666")
    svg.text(40, rowsY["vent"] + 4, "ventral MNs", size=11, anchor="start", fill="#666")
    svg.text(40, rowsY["Vm"] + 4, "ventral muscle", size=11, anchor="start", fill="#666")

    def bend_for(pre, post):
        (x1, y1), (x2, y2) = layout[pre], layout[post]
        if y1 != y2:
            return 0.04
        up = y1 <= rowsY["dors"]  # dorsal rows arc upward, ventral rows downward
        return (-0.22 if up else 0.22) * (1 if x2 > x1 else -1)

    for a_, b_, _ in iG:
        if a_ < b_:
            svg.edge(layout[a_], layout[b_], "gap", bend=bend_for(a_, b_), width=1.8)
    for pre, post, _ in iE:
        to_muscle = c[post] >= 8
        svg.edge(layout[pre], layout[post], "exc", bend=bend_for(pre, post), width=1.0 if to_muscle else 1.8,
                 opacity=0.45 if to_muscle else 0.9)
    for pre, post, _ in iI:
        to_muscle = c[post] >= 8
        svg.edge(layout[pre], layout[post], "inh", bend=bend_for(pre, post), width=1.2 if to_muscle else 2.0,
                 opacity=0.6 if to_muscle else 0.95)
    for cell, (x, y) in layout.items():
        svg.node(x, y, lab[cell], kind[cell])
    legend(svg, 860, stop + 470, [("exc", "excitatory (cholinergic)"), ("inh", "inhibitory (GABA)"), ("gap", "gap junction")])
    svg.text(860, stop + 535, "Fill: blue = excitatory MN, red = GABA MN, grey = muscle", size=10.5, anchor="start", fill="#333")
    svg.text(860, stop + 551, "DD inhibits dorsal, VD ventral muscle (same side;", size=10.5, anchor="start", fill="#333")
    svg.text(860, stop + 567, "the worm cross-inhibits; under audit)", size=10.5, anchor="start", fill="#333")
    svg.text(W / 2, 1235, "Source: data/ConnectivityMatrix_SixSegments_*.txt (row = post, col = pre); drawn by experiments/whole_network/connectivity_svg.py",
             size=9.5, fill="#888")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(svg.render())
    print(f"wrote {a.out}  boundary: {len(fwE)} exc fwd, {len(bwE)} exc bwd, {len(gj)} gap; segment: {len(iE)} E, {len(iI)} I")


if __name__ == "__main__":
    main()
