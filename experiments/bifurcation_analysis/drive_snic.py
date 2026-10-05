"""Focused evidence for SNIC onset under AVA and AVB command drive.

This script complements ``bifurcations.py`` with two compact
figures aimed specifically at classifying the lower command-drive transition.
For each command branch it combines:

* continuation of the resting equilibrium to its saddle-node;
* the critical *real* eigenvalue approaching zero at the fold;
* finite-amplitude dorsoventral muscle output immediately above the fold;
* period divergence and the SNIC scaling ``f^2 ~ I - I_SN``.

The canonical recovery timescale is ``tau_w=400 ms``, selected from a
single-segment sensitivity sweep balancing AVA and AVB dorsoventral phase.
"""

from argparse import ArgumentParser
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from drive_snic_tools import run  # noqa: E402


def parse_args():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--beta", type=float, default=1.03)
    parser.add_argument(
        "--tau-w",
        type=float,
        default=400.0,
        help="Recovery time constant in ms (default: canonical value 400)",
    )
    return parser.parse_args()


if __name__ == "__main__":
    arguments = parse_args()
    run(beta=arguments.beta, tau_w=arguments.tau_w)
