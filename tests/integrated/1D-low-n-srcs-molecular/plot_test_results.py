#!/usr/bin/env python3
"""Animate the density and source profiles from the molecular low-density test."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xhermes
from matplotlib.animation import FuncAnimation, PillowWriter


def main():
    """Read Hermes output and write a GIF of the profiles and density minima."""
    test_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=test_dir / "data")
    parser.add_argument(
        "--output",
        type=Path,
        default=test_dir / "low-n_sources_molecular_animation.gif",
    )
    args = parser.parse_args()
    plt.switch_backend("Agg")

    species = {
        "d": ("D", "#087e8b", "-"),
        "d+": (r"$\mathrm{D}^+$", "#3c4eb0", "--"),
        "d2": (r"$\mathrm{D}_2$", "#af541e", "-."),
    }
    sources = {
        "Sd2_low-n_association": ("Association", "#af541e", "-"),
        "Sd_low-n_recombination": ("Recombination", "#087e8b", "--"),
        "Sd+_low-n_external_src": ("External injection", "#3c4eb0", "-."),
        "Sd+_low-n_ionization": ("Ionisation", "#825c8f", ":"),
    }
    with xhermes.open(args.data, unnormalise=False, keep_yboundaries=False) as ds:
        floor_factor = ds.options["low_n_sources"]["floor_factor"]
        timescale = ds.options["low_n_sources"]["timescale"]
        source_scale = ds.metadata["Nnorm"] * ds.metadata["Omega_ci"]
        time = ds["t"].values / timescale
        length = ds.options["mesh"]["length"]
        cells = ds.sizes["pos"]
        position = (np.arange(cells) + 0.5) * length / cells
        densities = {
            name: ds[f"N{name}"].transpose("t", "pos").values
            / (floor_factor * ds.options[name]["density_floor"])
            for name in species
        }
        rates = {
            name: source_scale * ds[name].transpose("t", "pos").values
            for name in sources
        }

    fig = plt.figure(figsize=(9.2, 6.4), layout="constrained")
    grid = fig.add_gridspec(2, 2)
    density_ax = fig.add_subplot(grid[0, 0])
    source_ax = fig.add_subplot(grid[0, 1], sharex=density_ax)
    history_ax = fig.add_subplot(grid[1, :])
    title = fig.suptitle(
        "Molecular low-density stress test", fontsize=15, weight="bold"
    )

    density_lines = {}
    for name, (label, color, style) in species.items():
        values = densities[name]
        (density_lines[name],) = density_ax.plot(
            position, values[0], color=color, ls=style, label=label
        )
        history_ax.plot(time, values.min(axis=1), color=color, ls=style, label=label)

    density_top = 1.06 * max(1, *(values.max() for values in densities.values()))
    for ax in (density_ax, history_ax):
        ax.axhline(1.0, lw=1, color="#536171", alpha=0.65, label="Threshold")
        ax.axhline(0.8, lw=1, color="#536171", ls=":", label="Ion reserve")
        ax.set_ylim(0, density_top)
        ax.grid(alpha=0.17)
    density_ax.set(
        xlim=(0, length),
        xlabel="Position along field line [m]",
        ylabel="Density / threshold",
        title="Density profiles",
    )
    density_ax.legend(loc="lower left", ncol=2, fontsize=8)

    source_lines = {}
    for name, (label, color, style) in sources.items():
        (source_lines[name],) = source_ax.plot(
            position, rates[name][0], color=color, ls=style, label=label
        )
    source_ax.set(
        xlabel="Position along field line [m]",
        title="Pseudo-reaction rates",
        ylabel=r"Particle source [$\mathrm{m}^{-3}\,\mathrm{s}^{-1}$]",
        ylim=(0, 1.06 * max(rate.max() for rate in rates.values())),
    )
    source_ax.ticklabel_format(
        axis="y", style="sci", scilimits=(0, 0), useMathText=True
    )
    source_ax.grid(alpha=0.17)
    source_ax.legend(loc="upper right", fontsize=8)

    cursor = history_ax.axvline(time[0], lw=1.5, color="#263443")
    history_ax.set(
        xlabel=r"Time / source timescale $\tau$",
        xlim=(time[0], time[-1]),
        ylabel="Minimum density / threshold",
        title="Minimum over the domain",
    )

    def draw_frame(frame):
        """Update the two spatial profiles and the history cursor."""
        title.set_text(f"Molecular low-density stress test  |  t/τ = {time[frame]:.2f}")
        for name, line in density_lines.items():
            line.set_ydata(densities[name][frame])
        for name, line in source_lines.items():
            line.set_ydata(rates[name][frame])
        cursor.set_xdata([time[frame], time[frame]])

    animation = FuncAnimation(fig, draw_frame, frames=len(time), interval=100)
    animation.save(args.output, writer=PillowWriter(fps=10), dpi=100)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
