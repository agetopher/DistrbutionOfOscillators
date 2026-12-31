"""Render side-by-side AVB (Forward) | AVA (Backward) realized simple-worm curvature kappa(u, t) kymograms for each run."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent / "img"
OUT.mkdir(exist_ok=True)

DARK = "#16323F"
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelcolor": DARK,
    "xtick.color": DARK,
    "ytick.color": DARK,
    "text.color": DARK,
})


def render_pair(npz_path, tag, out_name, suptitle, avb_sub, ava_sub):
    d = np.load(npz_path)
    k_avb = d[f"kappa|{tag}|AVB"]
    k_ava = d[f"kappa|{tag}|AVA"]
    vmax = float(max(np.max(np.abs(k_avb)), np.max(np.abs(k_ava)), 6.3))
    t_max = k_avb.shape[1] * 0.05  # 20 s

    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.25), dpi=170, sharey=True)
    fig.patch.set_facecolor("white")

    for ax, arr, title in ((axes[0], k_avb, avb_sub), (axes[1], k_ava, ava_sub)):
        im = ax.imshow(
            arr,
            aspect="auto",
            origin="upper",
            extent=[0.0, t_max, 1.0, 0.0],
            cmap="RdBu_r",
            vmin=-vmax,
            vmax=vmax,
            interpolation="nearest",
        )
        ax.axhline(0.15, color="black", ls="--", lw=0.75, alpha=0.55)
        ax.axhline(0.85, color="black", ls="--", lw=0.75, alpha=0.55)
        ax.set_title(title, pad=5)
        ax.set_xlabel("Time in analysis window (s)")
        ax.set_xlim(0.0, t_max)

    axes[0].set_ylabel("Body u (0 = head, 1 = tail)")
    axes[0].set_yticks([0.0, 0.15, 0.5, 0.85, 1.0])
    axes[0].set_yticklabels(["0.0\n(head)", "0.15", "0.50", "0.85", "1.0\n(tail)"], fontsize=8.2)

    fig.suptitle(suptitle, fontsize=11.5, fontweight="bold", color=DARK, y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 0.915, 0.92])
    cax = fig.add_axes([0.928, 0.17, 0.017, 0.67])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Realized κ (L⁻¹)", fontsize=8.5)
    cb.ax.tick_params(labelsize=8)

    p = OUT / out_name
    fig.savefig(p, dpi=170)
    plt.close(fig)
    print("wrote", p)


def main():
    p1 = ROOT / "results/phase1_converged_2026-12-07/kymograms_held/kymograms.npz"
    p2 = ROOT / "results/phase2_steady_2026-12-07/kymograms_held/kymograms.npz"

    render_pair(
        p1,
        "de_2026-11-04_gen_0900_r0",
        "p1_x4_avb_ava.png",
        "Phase 1 · ×4 gen 900 (realized body curvature κ)",
        "AVB (Forward): P/A +0.73, +0.059 L/s",
        "AVA (Backward): P/A −0.64, −0.065 L/s",
    )
    render_pair(
        p1,
        "de_box10_2026-11-06_gen_0731_r0",
        "p1_x10_avb_ava.png",
        "Phase 1 · ×10 gen 731 (realized body curvature κ)",
        "AVB (Forward): P/A −0.06, −0.018 L/s",
        "AVA (Backward): P/A −0.70, −0.006 L/s",
    )
    render_pair(
        p2,
        "de_steady_x10_2026-12-07_gen_0300_r0",
        "p2_x10_avb_ava.png",
        "Phase 2 · ×10 steady gen 300 (realized body curvature κ)",
        "AVB (Forward): P/A +1.46, −0.036 L/s",
        "AVA (Backward): P/A −0.15, +0.006 L/s",
    )
    render_pair(
        p2,
        "de_steady_x4_2026-12-07_gen_0300_r0",
        "p2_x4_avb_ava.png",
        "Phase 2 · ×4 steady gen 300 (realized body curvature κ)",
        "AVB (Forward): P/A +0.57, −0.012 L/s",
        "AVA (Backward): P/A −0.19, +0.004 L/s",
    )


if __name__ == "__main__":
    main()
