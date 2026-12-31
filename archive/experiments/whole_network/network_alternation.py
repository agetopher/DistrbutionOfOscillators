import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'src'))

import numpy as np
import matplotlib.pyplot as plt
import settings
import network as NW                      # sets 102-cell params + loads full matrices (run() is guarded)
import alternation_tools
from alternation_tools import DEFAULT_PROTOCOL, amps as _amps, wave_gradient

'''
Command-interneuron alternation on the FULL 102-cell network.

Drives the network with alternating AVA / AVB command blocks and reads out the
dorsal and ventral muscle kymograms (body position anterior→posterior on y,
time on x). The question is whether AVA vs AVB reverses the direction of the
anterior↔posterior travelling wave (backward vs forward locomotion).

Integrates the reduced (V, w) system: synaptic fatigue is inert in the current
model (network.ode uses pre = s(V), the fatigue variable feeds back nowhere), so
V and w are the only dynamical variables. This matches network.ode exactly while
being ~40x faster and avoiding the stiff-solver trouble the full 3N state hits on
long runs. (If synaptic fatigue is ever re-enabled, revisit this.)

Drive switches are handled by integrating block-by-block on a fixed global time
grid, carrying the (V, w) state across each boundary.
'''

N       = settings.numCells
classes = NW.classes
MEDIA_DIR = os.path.join(os.path.dirname(__file__), '..', '..', 'media')

### Change Defaults
settings.G_syne = 0.07
settings.G_syni = 0.05
settings.G_gap = 0.015
MUSCLES_WITHOUT_RECOVERY = NW.muscle_indices()   # muscle cells (classes 8-9) have no w; use None to restore it
###
FIGURE_NAME = ('network_alternating_IAVA_IAVB_no_muscle_recovery.png'
               if MUSCLES_WITHOUT_RECOVERY is not None else 'network_alternating_IAVA_IAVB.png')

def simulate_protocol(protocol=DEFAULT_PROTOCOL, D=2.5, dt=20.0, x0=None):
    """Integrate the alternation protocol (muscle recovery per MUSCLES_WITHOUT_RECOVERY)."""
    return alternation_tools.simulate_protocol(
        protocol, D=D, dt=dt, x0=x0, recovery_free=MUSCLES_WITHOUT_RECOVERY)


def rhs(x, I):
    """Reduced (V, w) right-hand side for the full network (mirrors network.ode
    with the inert synaptic-fatigue variable dropped)."""
    return NW.rhs_vw(x, I, recovery_free_indices=MUSCLES_WITHOUT_RECOVERY)


def plot(t, V, IA, IB, protocol=DEFAULT_PROTOCOL, D=2.5, save=True):
    da, db = _amps(D)
    Dmax   = max(da, db)
    ts = t / 1000.0
    bounds = np.cumsum([d for _, d in protocol]) / 1000.0
    dor = np.where(classes == 8)[0]
    ven = np.where(classes == 9)[0]

    fig, ax = plt.subplots(3, 1, figsize=(13, 9), sharex=True,
                           height_ratios=[0.5, 1, 1])
    ax[0].plot(ts, IA, color='crimson',   lw=1.6, label='IAVA')
    ax[0].plot(ts, IB, color='steelblue', lw=1.6, label='IAVB')
    ax[0].legend(fontsize=8, ncol=2, loc='center left')
    ax[0].set_ylabel('drive (pA)')
    ax[0].set_ylim(0, Dmax * 1.25)
    Dstr = f"D={da} pA" if da == db else f"IAVA={da}, IAVB={db} pA"
    ax[0].set_title(f"Full network alternating AVA/AVB  (N={N}, {Dstr}, "
                    f"g_w={settings.g_w}, τ_w={settings.tau_w} ms, G_gap={settings.G_gap}"
                    f"{', muscles without w' if MUSCLES_WITHOUT_RECOVERY is not None else ''})")

    for a, idx, nm in ((ax[1], dor, 'Dorsal'), (ax[2], ven, 'Ventral')):
        im = a.imshow(V[idx], aspect='auto', origin='upper',
                      extent=[ts[0], ts[-1], len(idx), 0], cmap='viridis',
                      vmin=settings.L, vmax=settings.H)
        a.set_ylabel(f'{nm} muscle\n(ant→post)')
        fig.colorbar(im, ax=a, label='mV', pad=0.01)
    ax[2].set_xlabel('time (s)')
    for a in ax:
        for b in bounds[:-1]:
            a.axvline(b, color='w', ls=':', lw=0.9)

    fig.tight_layout()
    if save:
        fname = os.path.join(MEDIA_DIR, FIGURE_NAME)
        plt.savefig(fname, dpi=140)
        print(f"Saved → {fname}")
    plt.show()


def run(protocol=DEFAULT_PROTOCOL, D=2.5, dt=20.0, save=True):
    """D : scalar, or (D_AVA, D_AVB) pair to drive the two commands at different
    amplitudes within a single run."""
    t, V, IA, IB = simulate_protocol(protocol, D=D, dt=dt)

    da, db = _amps(D)
    Dstr   = f"D={da} pA" if da == db else f"IAVA={da}, IAVB={db} pA"
    bounds = np.cumsum([d for _, d in protocol])
    starts = np.concatenate([[0.0], bounds[:-1]])
    print(f"Full-network command alternation  ({Dstr}, g_w={settings.g_w}, G_gap={settings.G_gap}, "
          f"muscle recovery {'removed' if MUSCLES_WITHOUT_RECOVERY is not None else 'kept'}):")
    for (phase, _), s, e in zip(protocol, starts, bounds):
        _, slope = wave_gradient(t, V, s, e, dt)
        if np.isnan(slope):
            direction = "no clean oscillation"
        elif abs(slope) < 1.0:
            direction = "≈synchronous (no clear wave)"
        else:
            direction = "A→P wave" if slope > 0 else "P→A wave"
        print(f"  {s/1000:5.0f}-{e/1000:2.0f}s  {phase:>4}  "
              f"dorsal phase gradient = {slope:+6.1f} ms/row  → {direction}")

    plot(t, V, IA, IB, protocol=protocol, D=D, save=save)


if __name__ == '__main__':
    run(D=(3.0, 2.5), save=False)
    
