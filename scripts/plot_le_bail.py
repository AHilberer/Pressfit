#!/usr/bin/env python3
"""Plot a Le Bail result exported by Ringo (Le Bail panel > Export...), in the usual style of
the literature: observed points, calculated profile, background, one row of reflection ticks per
phase and the difference curve underneath.

Requires numpy and matplotlib.

Examples:
    python plot_le_bail.py result.json                     # opens a window
    python plot_le_bail.py result.json -o figure.pdf       # vector file (pdf, svg, eps, png...)
    python plot_le_bail.py result.json --axis q --range 1.5 6 --phases -o figure.png
"""

import argparse
import json
import math
import sys

import numpy as np

# Colors: neutral inks for the data, fixed categorical slots for the model and the phases.
INK = "#191919"
SECONDARY = "#666666"
CALCULATED = "#ec4647"
DIFFERENCE = "#257de0"
# Phases take these in order (never cycled: past the last one they repeat, which only happens
# with more than six phases).
PHASE_COLORS = ["#008a17", "#6a4ce2", "#f47230", "#00b894", "#ee7fac", "#f2a600"]

AXIS_LABELS = {
    "2theta": r"2$\theta$ (deg)",
    "d": r"$d$ ($\mathrm{\AA}$)",
    "q": r"$q$ ($\mathrm{\AA}^{-1}$)",
}


def convert(two_theta, axis, wavelength):
    """2theta (degrees) on the requested axis."""
    two_theta = np.asarray(two_theta, dtype=float)
    if axis == "2theta":
        return two_theta
    sine = np.sin(np.radians(two_theta) / 2.0)
    if axis == "d":
        return wavelength / (2.0 * sine)
    return 4.0 * math.pi * sine / wavelength


def array(values):
    """JSON list (null for undefined values) as a float array (NaN for null)."""
    return np.array([np.nan if v is None else v for v in values], dtype=float)


def value_text(entry, digits):
    """'3.97812(14)' from a value with its error, or the bare value if it was not refined."""
    value = entry["value"]
    error = entry.get("k_sigma") or entry.get("sigma")
    if not error or not math.isfinite(error) or error <= 0:
        return f"{value:.{digits}f}"
    decimals = max(0, min(9, 1 - math.floor(math.log10(error))))
    scaled = round(error * 10**decimals)
    if scaled >= 100 and decimals > 0:
        decimals -= 1
        scaled = round(error * 10**decimals)
    return f"{value:.{decimals}f}({scaled})"


def cell_text(phase):
    """Free cell parameters of a phase, e.g. 'a = 3.97812(14) A'."""
    cell = phase["cell"]
    parts = []
    names = {"a": "a", "b": "b", "c": "c", "alpha": r"\alpha", "beta": r"\beta", "gamma": r"\gamma"}
    for key, symbol in names.items():
        entry = cell[key]
        if not entry["refined"]:
            continue
        unit = r"\,\mathrm{\AA}" if key in "abc" else r"^\circ"
        parts.append(f"${symbol}$ = {value_text(entry, 5)}${unit}$")
    return ", ".join(parts)


def parse_arguments(argv):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("json", help="file exported by Ringo")
    parser.add_argument("-o", "--output", help="save to this file instead of opening a window")
    parser.add_argument("--axis", choices=["2theta", "d", "q"], default="2theta")
    parser.add_argument("--range", nargs=2, type=float, metavar=("MIN", "MAX"),
                        help="range shown, on the chosen axis")
    parser.add_argument("--phases", action="store_true",
                        help="draw each phase's contribution (above the background)")
    parser.add_argument("--no-background", action="store_true", help="hide the background")
    parser.add_argument("--no-stats", action="store_true",
                        help="hide the agreement indices and the cells")
    parser.add_argument("--title", help="title of the figure")
    parser.add_argument("--size", nargs=2, type=float, default=(7.0, 4.5),
                        metavar=("WIDTH", "HEIGHT"), help="figure size in inches")
    parser.add_argument("--dpi", type=int, default=300, help="resolution of bitmap outputs")
    parser.add_argument("--marker-size", type=float, default=3.0)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_arguments(argv)
    import matplotlib

    if args.output:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with open(args.json, encoding="utf-8") as file:
        result = json.load(file)
    if result.get("format") != "ringo-le-bail":
        sys.exit(f"{args.json} is not a Le Bail export of Ringo")

    wavelength = result["profile"]["wavelength"]
    data = result["data"]
    x = convert(data["two_theta"], args.axis, wavelength)
    observed = array(data["observed"])
    calculated = array(data["calculated"])
    background = array(data["background"])
    difference = array(data["difference"])
    excluded = np.array(data["excluded"], dtype=bool)

    shown = np.isfinite(x)
    if args.range:
        low, high = sorted(args.range)
        shown &= (x >= low) & (x <= high)
    if not shown.any():
        sys.exit("no point in the range")
    x_min, x_max = x[shown].min(), x[shown].max()

    plt.rcParams.update({
        "font.size": 9,
        "axes.linewidth": 0.8,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "legend.frameon": False,
    })
    figure, axes = plt.subplots(figsize=tuple(args.size), constrained_layout=True)

    # Vertical layout: pattern on top, then one row of ticks per phase, then the difference.
    kept = shown & ~excluded
    top = np.nanmax(np.where(shown, np.fmax(observed, calculated), np.nan))
    bottom = np.nanmin(np.where(kept, np.fmin(observed, calculated), np.nan))
    span = top - bottom
    phases = result["phases"]
    tick_height = 0.05 * span
    tick_gap = 0.025 * span
    first_tick = bottom - 0.04 * span - tick_height
    tick_rows = [first_tick - i * (tick_height + tick_gap) for i in range(len(phases))]
    diff_values = difference[kept & np.isfinite(difference)]
    diff_top = diff_values.max() if diff_values.size else 0.0
    diff_bottom = diff_values.min() if diff_values.size else 0.0
    last_row = tick_rows[-1] if tick_rows else bottom
    diff_offset = last_row - 0.05 * span - diff_top

    # Excluded regions.
    for low, high in result["refinement"]["excluded"]:
        ends = convert([low, high], args.axis, wavelength)
        axes.axvspan(ends.min(), ends.max(), color="#efefef", zorder=0, lw=0)

    axes.plot(x[shown], observed[shown], linestyle="none", marker="o",
              markersize=args.marker_size, markerfacecolor="none", markeredgecolor=INK,
              markeredgewidth=0.6, label="Observed", zorder=2)
    axes.plot(x[shown], calculated[shown], color=CALCULATED, lw=1.0, label="Calculated",
              zorder=3)
    if not args.no_background:
        axes.plot(x[shown], background[shown], color=SECONDARY, lw=0.8, ls="--",
                  label="Background", zorder=1)
    if args.phases and len(phases) > 1:
        for index, (phase, curve) in enumerate(zip(phases, data["phases"])):
            color = PHASE_COLORS[index % len(PHASE_COLORS)]
            axes.plot(x[shown], (array(curve) + background)[shown], color=color, lw=0.7,
                      alpha=0.9, zorder=1)
    masked = np.where(kept, difference, np.nan)
    axes.plot(x[shown], masked[shown] + diff_offset, color=DIFFERENCE, lw=0.8,
              label="Difference", zorder=2)
    axes.axhline(diff_offset, color=SECONDARY, lw=0.4, zorder=1)

    # Reflection ticks, one row per phase, named in the legend by a tick of its color.
    for index, (phase, row) in enumerate(zip(phases, tick_rows)):
        color = PHASE_COLORS[index % len(PHASE_COLORS)]
        positions = np.array([r["two_theta"] for r in phase["reflections"] if r["in_range"]])
        if positions.size:
            positions = convert(positions, args.axis, wavelength)
            positions = positions[(positions >= x_min) & (positions <= x_max)]
        axes.vlines(positions, row, row + tick_height, color=color, lw=0.8)
        with_curve = args.phases and len(phases) > 1
        axes.plot([], [], color=color, marker="|", markersize=8, markeredgewidth=1.0,
                  linestyle="-" if with_curve else "none", lw=0.7, label=phase["name"])

    axes.set_xlim(x_min, x_max)
    axes.set_ylim(diff_offset + diff_bottom - 0.04 * span, top + 0.05 * span)
    axes.set_xlabel(AXIS_LABELS[args.axis])
    axes.set_ylabel("Intensity (arb. units)")
    axes.set_yticks([])
    axes.legend(loc="upper right", fontsize=8, handlelength=1.6)
    if args.title:
        axes.set_title(args.title)

    if not args.no_stats:
        statistics = result["statistics"]
        lines = [
            rf"$R_{{wp}}$ = {statistics['rwp']:.2f} %,  $R_p$ = {statistics['rp']:.2f} %,  "
            rf"$\chi^2$ = {statistics['reduced_chi2']:.2f}"
        ]
        for phase in phases:
            text = cell_text(phase)
            if text:
                lines.append(f"{phase['name']}: {text}")
        lines.append(rf"$\lambda$ = {wavelength:.5f} $\mathrm{{\AA}}$")
        axes.text(0.99, 0.70, "\n".join(lines), transform=axes.transAxes, ha="right", va="top",
                  fontsize=7.5, color=INK, linespacing=1.4)

    if args.output:
        figure.savefig(args.output, dpi=args.dpi)
        print(f"Saved {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
