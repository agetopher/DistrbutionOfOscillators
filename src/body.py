"""Body test: drive a simple-worm rod with the muscle D - V signal of a network run and measure the swimming/crawling outcome.

Mapping (ported from results/de_compare_2026-11-09/scripts/best_body.py):
  - 18 muscle positions u_j = 0.15 + 0.70 (j + 1/2) / 18 along the body (0 = head), segment-major, head first; the input of position j is
    D_j - V_j (dorsal muscle j minus ventral muscle j) over the scored window (the last ``analysis_ms`` of the run);
  - natural cubic spline in position onto the 95 rod points; ``ends='held'`` clamps u to [u_0, u_17] (end values extended), ``'zero'`` sets
    the curvature to 0 outside 0.15-0.85;
  - scaled so that peak |alpha| = ``amp`` (6.3 per body length); rod ``Worm(95, 0.05)`` (assumed 1 time unit = 1 s), beta = gamma = 0, drag ratio K.
Returns directed speed (L/s, + = the commanded direction: AVB head-first, AVA tail-first), straightness (|displacement| / path length) and the
body shape every 0.5 s.  simple-worm (FEniCS) is imported lazily: without it ``body_test`` returns NaNs and a message.
"""

import numpy as np
from scipy.interpolate import CubicSpline

import model

N_ROD, DT_S, U0, U1, AMP = 95, 0.05, 0.15, 0.85, 6.3
POSITIONS = U0 + (U1 - U0) * (np.arange(18) + 0.5) / 18
ENDS = ("held", "zero")
SIGN = {"AVB": 1.0, "AVA": -1.0}
_DORSAL, _VENTRAL = model.CLASSES == 8, model.CLASSES == 9


def dv_signal(t_ms, V, window_ms=20000.0):
    """(18, steps) D - V of the muscles, resampled every DT_S over the last ``window_ms`` of a run (t_ms, V (102 x time))."""
    assert np.all(np.diff(model.SEGMENT[_DORSAL]) >= 0) and np.all(np.diff(model.SEGMENT[_VENTRAL]) >= 0)  # segment-major order
    keep = t_ms >= t_ms[-1] - window_ms - 1e-6
    t = t_ms[keep] - t_ms[keep][0]
    dv = V[_DORSAL][:, keep] - V[_VENTRAL][:, keep]
    ts = np.arange(0.0, window_ms, 1000.0 * DT_S)
    return np.array([np.interp(ts, t, x) for x in dv])


def curvature(dv, ends="held", amp=AMP, n=N_ROD):
    """(n, steps) rod curvature from the (18, steps) muscle signal, peak |alpha| = amp."""
    if ends not in ENDS:
        raise ValueError(f"ends must be one of {ENDS}")
    u = np.linspace(0.0, 1.0, n)
    alpha = CubicSpline(POSITIONS, dv, axis=0, bc_type="natural")(np.clip(u, POSITIONS[0], POSITIONS[-1]))
    if ends == "zero":
        alpha[(u < U0) | (u > U1)] = 0.0
    peak = np.abs(alpha).max()
    return alpha * (amp / peak) if peak > 0 else alpha


def body_test(t_ms, V, command, ends="held", K=10.0, amp=AMP, window_ms=20000.0, dv=None):
    """dict(speed, straightness, traj (steps/10 x 3 x n), kappa (n x steps), alpha_in (n x steps), message).
    ``dv`` (from ``dv_signal``) can be passed to reuse it."""
    out = {"speed": np.nan, "straightness": np.nan, "traj": None, "kappa": None, "alpha_in": None, "message": ""}
    try:
        from simple_worm.controls import ControlsNumpy
        from simple_worm.material_parameters import MaterialParametersFenics
        from simple_worm.worm import Worm
    except Exception as exc:  # noqa: BLE001 - simple-worm / DOLFIN missing or broken
        out["message"] = f"simple-worm unavailable ({type(exc).__name__}: {exc}); body results are NaN"
        return out
    try:
        alpha = curvature(dv_signal(t_ms, V, window_ms) if dv is None else dv, ends, amp)
        worm = Worm(N_ROD, DT_S)
        worm.initialise(MP=MaterialParametersFenics(K=K))
        zn, zm, xs, ks = np.zeros(N_ROD), np.zeros(N_ROD - 1), [], []
        for k in range(alpha.shape[1]):
            frame = worm.update_solution(ControlsNumpy(alpha=alpha[:, k], beta=zn, gamma=zm).to_fenics(worm)).to_numpy()
            xs.append(frame.x.copy())
            ks.append(frame.alpha.copy())
        xs = np.array(xs)  # steps x 3 x n
        e = xs[0, :, 0] - xs[0, :, -1]
        e /= np.linalg.norm(e)  # rod node 0 (head) minus the last node: head-first travel is positive along it
        com = xs.mean(axis=2)
        disp = float((com[-1] - com[0]) @ e)
        path = float(np.sum(np.linalg.norm(np.diff(com, axis=0), axis=1)))
        out.update(
            speed=SIGN[command] * disp / (window_ms / 1000.0),
            straightness=abs(disp) / path if path else np.nan,
            traj=xs[::10],
            kappa=np.array(ks, dtype=float).T,
            alpha_in=alpha,
        )
    except Exception as exc:  # noqa: BLE001
        out["message"] = f"body test failed ({type(exc).__name__}: {exc})"
    return out


def plot_kymogram(alpha_in, kappa, path, title="", dt_s=DT_S, speed=None, straightness=None):
    """Side-by-side kymogram of prescribed muscle curvature alpha(u, t) vs. realized rod curvature kappa(u, t).

    Head u = 0 is at the top, tail u = 1 at the bottom, time (s) on the x-axis, symmetric RdBu_r colormap centered at 0.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    alpha_in = np.asarray(alpha_in, dtype=float)
    kappa = np.asarray(kappa, dtype=float)
    if alpha_in.ndim != 2 or kappa.ndim != 2 or alpha_in.shape != kappa.shape:
        raise ValueError(f"alpha_in and kappa must be matching 2D arrays of shape (n_rod, steps); got {alpha_in.shape} vs {kappa.shape}")
    if alpha_in.size == 0:
        raise ValueError("alpha_in and kappa must be non-empty")
    if not np.isfinite(dt_s) or float(dt_s) <= 0.0:
        raise ValueError(f"dt_s must be finite and > 0 (got {dt_s!r})")
    t_s = alpha_in.shape[1] * float(dt_s)
    finite_max = [float(np.nanmax(np.abs(a))) for a in (alpha_in, kappa) if np.isfinite(a).any()]
    vmax = max(finite_max) if finite_max else 1.0
    if not np.isfinite(vmax) or vmax <= 0.0:
        vmax = 1.0

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), sharey=True, constrained_layout=True)
    kw = dict(origin="upper", aspect="auto", extent=[0.0, t_s, 1.0, 0.0], cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    im = axes[0].imshow(alpha_in, **kw)
    axes[0].set_title(r"Prescribed muscle curvature $\alpha(u, t)$", fontsize=10)
    axes[0].set_xlabel("time (s)")
    axes[0].set_ylabel("body position u (0 = head, 1 = tail)")
    axes[1].imshow(kappa, **kw)
    axes[1].set_title(r"Realized rod curvature $\kappa(u, t)$", fontsize=10)
    axes[1].set_xlabel("time (s)")

    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.9, pad=0.02)
    cbar.set_label(r"curvature ($L^{-1}$)")

    parts = [title] if title else []
    if speed is not None and np.isfinite(speed):
        parts.append(f"speed = {speed:+.4f} L/s")
    if straightness is not None and np.isfinite(straightness):
        parts.append(f"straightness = {straightness:.3f}")
    if parts:
        fig.suptitle("  |  ".join(parts), fontsize=10)

    fig.savefig(path, dpi=150)
    plt.close(fig)
