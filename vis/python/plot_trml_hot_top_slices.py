#!/usr/bin/env python3
"""Plot evenly spaced x–z slices for the TRML hot-top pilot.

Pass the complete primitive dumps from the cooling handoff and its continuations:
  python vis/python/plot_trml_hot_top_slices.py --output slices.png path/to/bin/*.prim.*.bin
"""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize

from bin_convert import read_binary_as_athdf


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("dumps", type=Path, nargs="+", help="Complete primitive dumps")
    parser.add_argument("--output", type=Path, required=True, help="Output figure path")
    args = parser.parse_args()

    # Reflecting spin-up handoff and driven_hot_top.athinput parameters.
    handoff_time = 10.0
    t_cold = 0.012
    t_cool = 0.2696679968
    t_eddy = 20 * t_cool
    paths = {}
    for path in args.dumps:
        with path.open("rb") as file:
            file.readline()
            file.readline()
            time = float(file.readline().split(b"=", 1)[1])
        paths[(time - handoff_time) / t_eddy] = path

    times = np.array(sorted(paths))
    targets = np.linspace(times[0], times[-1], 11)
    selected = [times[np.argmin(abs(times - target))] for target in targets]
    if len(set(selected)) != len(targets):
        parser.error("provide enough complete dumps to select 11 distinct times")

    snapshots = []
    for time in selected:
        path = paths[time]
        frame = read_binary_as_athdf(str(path), quantities=["dens", "eint", "velz"],
                                     dtype="float64")
        # Use the first cell on the positive-y side of the midplane.
        j = frame["x2v"].searchsorted(0.0)
        rho = frame["dens"][:, j, :]
        eint = frame["eint"][:, j, :]
        velocity = frame["velz"][:, j, :]
        if not np.all(np.isfinite(rho) & (rho > 0) & np.isfinite(eint)
                      & (eint > 0) & np.isfinite(velocity)):
            raise ValueError(f"{path}: slice contains invalid fluid data")
        temp = (2 / 3) * eint / rho
        # Treat float32 roundoff at the cold floor as zero cooling.
        floor = t_cold * (1 + 4 * np.finfo(np.float32).eps)
        active = (temp > floor) & (temp <= t_cold * np.sqrt(10))
        loss = np.where(active, eint / t_cool, 0.0)
        snapshots.append((frame["x3f"], frame["x1f"], (temp / t_cold, velocity, loss)))

    vmax = np.ceil(10 * max(np.abs(fields[1]).max() for _, _, fields in snapshots)) / 10
    loss_values = np.concatenate([fields[2][fields[2] > 0] for _, _, fields in snapshots])
    loss_min = 10 ** np.floor(np.log10(loss_values.min()))
    loss_max = np.ceil(loss_values.max())
    loss_cmap = plt.get_cmap("viridis").copy()
    loss_cmap.set_bad("#e9ebef")
    styles = (
        ("Temperature", "magma", LogNorm(0.3, 65), r"$T/T_{\rm cold}$", [0.5, 1, 2, 5, 10, 20, 50]),
        (r"Signed $v_z$", "RdBu_r", Normalize(-vmax, vmax), "Code velocity units", [-vmax, 0, vmax]),
        ("Local cooling rate", loss_cmap, LogNorm(loss_min, loss_max),
         "Volumetric loss rate (code units)\nGray = zero cooling",
         [tick for tick in (0.001, 0.01, 0.1, 0.2, 0.5, 1, 2, 3, 4) if loss_min <= tick <= loss_max]),
    )
    fig, axes = plt.subplots(len(selected), 3, figsize=(13.7, 1.25 * len(selected) + 1.2),
                             sharex=True, sharey=True, layout="constrained")
    for col, (title, cmap, norm, label, ticks) in enumerate(styles):
        axes[0, col].set_title(title, weight="semibold")
        for row, (z, x, fields) in enumerate(snapshots):
            ax = axes[row, col]
            data = np.ma.masked_equal(fields[col], 0) if col == 2 else fields[col]
            image = ax.pcolormesh(z, x, data.T, cmap=cmap, norm=norm, shading="flat")
            ax.axvline(0, color="#679fa2", ls=":", lw=0.95)
            ax.set(xlim=(-2, 2), ylim=(-0.5, 0.5), aspect="equal", xticks=[-2, -1, 0, 1, 2],
                   yticks=[-0.5, 0, 0.5])
            if col == 0:
                ax.set_ylabel(rf"{selected[row]:.2f} $t_{{\rm eddy}}$" + "\n$x$")
        axes[-1, col].set_xlabel("$z$")
        bar = fig.colorbar(image, ax=axes[:, col], location="bottom", aspect=26, format="%g",
                           label=label, ticks=ticks)
        bar.minorticks_off()
    fig.suptitle(r"Cold layer evolution · $x$–$z$ slice at $y=0$", weight="semibold")
    fig.savefig(args.output, dpi=190)


if __name__ == "__main__":
    main()
