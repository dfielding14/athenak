#!/usr/bin/env python3
"""Compare early x–z slices of cooling scalars on one isothermal flow.

The run directory contains complete primitive dumps in handoff/bin and cooling/bin,
plus parameters.json with chi, eddy (turnover time), handoff (code time), and
exponents (log10 of each cooling-time ratio in scalar order).
"""

import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from bin_convert import read_binary_as_athdf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run = args.run_directory
    params = json.loads((run / "parameters.json").read_text())
    keys = [f"s_{i:02d}" for i in range(len(params["exponents"]))]
    cold = 1 / params["chi"]

    dumps = {}
    for directory in (run / "handoff", run / "cooling"):
        for path in sorted((directory / "bin").glob("*.prim.*.bin")):
            with path.open("rb") as file:
                file.readline()
                file.readline()
                time = float(file.readline().split(b"=", 1)[1])
            dumps[(time - params["handoff"]) / params["eddy"]] = path

    targets = np.linspace(0, 4, 10)
    if not dumps or min(dumps) != 0 or max(dumps) < targets[-1]:
        parser.error("provide snapshots from the handoff through four eddy turnovers")
    times = sorted(dumps)
    selected = [min(times, key=lambda tau: abs(tau - target)) for target in targets]
    if len(set(selected)) != len(targets):
        parser.error("provide enough snapshots for ten distinct times")

    fig, axes = plt.subplots(len(selected), len(keys), figsize=(13.9, 14.4),
                             layout="constrained", sharex=True, sharey=True, squeeze=False)
    norm = LogNorm(cold, 1)
    for row, tau in enumerate(selected):
        frame = read_binary_as_athdf(str(dumps[tau]), quantities=keys, dtype="float32")
        j = frame["x2v"].searchsorted(0.0)
        if frame["x2f"][j] != 0.0:
            raise ValueError(f"{dumps[tau]}: expected a cell face at y=0")
        for col, (key, ax) in enumerate(zip(keys, axes[row])):
            field = frame[key][:, j, :].T
            if not np.isfinite(field).all() or field.min() < cold - 2e-7 or field.max() > 1 + 2e-7:
                raise ValueError(f"{dumps[tau]}: {key} outside the allowed scalar range")
            mesh = ax.pcolormesh(frame["x3f"], frame["x1f"], field, cmap="magma",
                                 norm=norm, shading="flat")
            ax.axvline(0.0, color="#83949a", lw=.8, ls=":")
            ax.set(aspect="equal", xticks=[-1.5, -1, -.5, 0, .5, 1, 1.5], yticks=[-.5, 0, .5])
            if row == 0:
                ax.set_title(rf'$10^{{{params["exponents"][col]:g}}}$', weight="semibold")
            if col == 0:
                ax.set_ylabel(rf"{tau:.2f} $t_{{\rm eddy}}$" + "\n$x$")
            if row == len(selected) - 1:
                ax.set_xlabel("$z$")
    ticks = [tick for tick in (.02, .05, .1, .2, .5, 1) if tick > cold]
    bar = fig.colorbar(mesh, ax=axes, location="bottom", shrink=.55, pad=.02,
                       ticks=[cold, *ticks], label=r"Passive scalar $s$", format="%g")
    bar.minorticks_off()
    fig.suptitle(r"Isothermal passive scalars · $x$–$z$ slices at $y=0$ · columns show "
                 r"$t_{\rm cool,min}/t_{\rm eddy}$", weight="semibold")
    fig.savefig(args.output, dpi=175)


if __name__ == "__main__":
    main()
