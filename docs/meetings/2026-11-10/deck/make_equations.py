"""Render the cost-term equations (matplotlib mathtext) to transparent PNGs at true 15 pt size; writes eq/sizes.json (inches)."""
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
D = Path(__file__).parent / "eq"; D.mkdir(exist_ok=True)
plt.rcParams.update({"mathtext.fontset": "cm"})
EQ = {
 "span": [r"$\delta_s = \frac{1}{2\pi}\,\arg\!\left(X_s\,\overline{X_{s+1}}\right) \in (-\frac{1}{2}, \frac{1}{2}],\qquad \mathrm{P/A} = \sum_{s=0}^{4} \delta_s$",
          r"$\mathrm{term} = d(\mathrm{P/A}, B_c) = \max\left(B_c^{\mathrm{lo}} - \mathrm{P/A},\ 0,\ \mathrm{P/A} - B_c^{\mathrm{hi}}\right)$"],
 "dv":   [r"$\theta_s = \left|\frac{1}{2\pi}\,\arg\!\left(X^{D}_s\,\overline{X^{V}_s}\right)\right| \in [0, \frac{1}{2}]$",
          r"$\mathrm{term} = \Delta_{DV} = \frac{1}{6}\sum_{s=0}^{5}\left|\theta_s - \frac{1}{2}\right|$"],
 "freq": [r"$f$ = fundamental of D$-$V in the segment with the largest swing",
          r"$\mathrm{term} = d(f, [0.25, 0.6]) = \max\left(0.25 - f,\ 0,\ f - 0.6\right)$"],
 "lin":  [r"$\tau_s = \frac{1000}{f}\sum_{k<s}\delta_k\ \ \mathrm{(ms)},\qquad \hat\tau_s = a + b\,s\ \ \mathrm{(least\ squares)}$",
          r"$\mathrm{term} = 1 - R^2 = \frac{\sum_s (\tau_s - \hat\tau_s)^2}{\sum_s (\tau_s - \bar\tau)^2}$"],
 "ui":   [r"$n_s = \frac{\delta_s}{\sum_k \delta_k},\qquad \mathrm{UI} = \sqrt{\frac{1}{5}\sum_{s=0}^{4}\left(n_s - \frac{1}{5}\right)^2}$",
          r"$\mathrm{term} = \min(\mathrm{UI},\ 0.4)$ if $\mathrm{P/A} \in B_c$, else $0$"],
}
sizes = {}
for k, lines in EQ.items():
    fig = plt.figure(figsize=(8, 1.4))
    for i, s in enumerate(lines):
        fig.text(0.0, 1 - (i + 0.5) / len(lines), s, fontsize=15, color="#16323F", va="center", ha="left")
    fig.savefig(D / f"{k}.png", dpi=300, transparent=True, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    from PIL import Image
    w, h = Image.open(D / f"{k}.png").size; sizes[k] = [round(w / 300, 3), round(h / 300, 3)]
json.dump(sizes, open(D / "sizes.json", "w"), indent=1); print(sizes)
