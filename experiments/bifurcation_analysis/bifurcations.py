"""Command-drive, recovery-slope, and synaptic-steepness bifurcation analysis of the
single segment. Choose the analysis with MODE below. The reusable machinery lives in
``src/bifurcation_tools.py``."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'src'))

import numpy as np

import segment
import settings
from bifurcation_tools import (
    sweep,
    osc_window,
    plot_bifurcation,
    sweep_hysteresis,
    plot_branches,
    analyze_k_syn,
    plot_k_syn_analysis,
    analyze_stability,
    plot_stability,
    analyze_beta,
    plot_beta_stability,
)

settings.reset_defaults()
segment.configure()


if __name__ == '__main__':
    # MODE: 'beta'        -> fix command drive, sweep recovery slope beta with the
    #                        reduced (V,w) analysis (fixed-point Hopf + bistable window)
    #       'drive'       -> fix beta, sweep command drive with up/down hysteresis
    #       'bifurcation' -> fix beta, sweep command drive from rest (no hysteresis)
    #       'eigen'       -> locate & type the bifurcations via the reduced (V,w)
    #                        equilibrium/eigenvalue analysis (SNIC + upper Hopf)
    #       'k_syn'       -> zero-command continuation in synaptic steepness
    MODE  = 'bifurcation'
    DRIVE = 2.5          # pA, the active command-interneuron current (try 2.0 or 2.5)

    if MODE == 'k_syn':
        result = analyze_k_syn()
        plot_k_syn_analysis(result, save=True)

    elif MODE == 'eigen':
        res_ava = analyze_stability('AVA')
        res_avb = analyze_stability('AVB')
        plot_stability([res_ava, res_avb], save=True)

    elif MODE == 'beta':
        betas = np.arange(0.8, 2.001, 0.02)
        res_ava = analyze_beta('AVA', drive=DRIVE, betas=betas)
        res_avb = analyze_beta('AVB', drive=DRIVE, betas=betas)
        plot_beta_stability([res_ava, res_avb], save=False)

    elif MODE == 'bifurcation':
        drive = np.arange(0.0, 6.01, 0.01)
        print(f"AVA branch (IAVA swept 0–6 pA, IAVB=0), each point from rest:")
        rec_ava = sweep('AVA', drive, continued=False)
        print(f"AVB branch (IAVB swept 0–6 pA, IAVA=0), each point from rest:")
        rec_avb = sweep('AVB', drive, continued=False)

        for name, rec in (('AVA', rec_ava), ('AVB', rec_avb)):
            lo, hi = osc_window(rec)
            print(f"\n{name}: oscillates for drive in {lo:.2f}–{hi:.2f} pA"
                  if not np.isnan(lo)
                  else f"\n{name}: no oscillation over the drive range")

        plot_bifurcation([rec_ava, rec_avb], save=False)

    elif MODE == 'drive':
        drive = np.arange(0.0, 6.01, 0.01)
        ava_up, ava_dn = sweep_hysteresis('AVA', drive)
        avb_up, avb_dn = sweep_hysteresis('AVB', drive)

        for name, up, dn in (('AVA', ava_up, ava_dn), ('AVB', avb_up, avb_dn)):
            lo_up, hi_up = osc_window(up)
            lo_dn, hi_dn = osc_window(dn)
            lower_gap = abs(lo_up - lo_dn)   # bistability at the oscillation-birth edge
            upper_gap = abs(hi_up - hi_dn)   # bistability at the oscillation-death edge
            bistable  = (lower_gap > 1e-9) or (upper_gap > 1e-9)
            print(f"\n{name}: up oscillates {lo_up:.2f}–{hi_up:.2f} pA | "
                  f"down oscillates {lo_dn:.2f}–{hi_dn:.2f} pA")
            print(f"      lower-edge gap = {lower_gap:.2f} pA | "
                  f"upper-edge gap = {upper_gap:.2f} pA  "
                  + ("→ HYSTERESIS / bistable region" if bistable else "→ no hysteresis"))

        plot_branches([('AVA', ava_up, ava_dn), ('AVB', avb_up, avb_dn)], save=False)
