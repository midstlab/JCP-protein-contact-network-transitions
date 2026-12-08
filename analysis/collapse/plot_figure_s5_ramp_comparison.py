"""Build Supplementary Figure S5 from attraction- and temperature-ramp outputs.

Panels A--B use the attraction-strength ramp output.  Panels C--D use the
thermal heating/cooling output.  The script deliberately reads the exported
tables, so no trajectory or simulation calculation is rerun.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
ATTRACTION_RAMP = ROOT / "data/figure_inputs/ramp_up_down_current.csv"
THERMAL_RAMP = ROOT / "data/figure_inputs/heating_cooling_current.csv"
OUTPUT_DIR = ROOT / "reproduced"

COLORS = {"up": "#1f77b4", "down": "#ff7f0e", "heating": "#1f77b4", "cooling": "#ff7f0e"}
MARKERS = {"up": "o", "down": "s", "heating": "o", "cooling": "s"}
DISPLAY_NAMES = {"up": "ramp up", "down": "ramp down", "heating": "heating", "cooling": "cooling"}


def plot_ramps(ax, data, x_column, y_column, y_sem_column, directions):
    """Plot the two sequential ramps with their standard-error bars."""
    for direction in directions:
        subset = data.loc[data["direction"] == direction].sort_values(x_column)
        ax.errorbar(
            subset[x_column],
            subset[y_column],
            yerr=subset[y_sem_column],
            color=COLORS[direction],
            marker=MARKERS[direction],
            markersize=4.8,
            linewidth=1.6,
            elinewidth=1.0,
            capsize=2.2,
            label=DISPLAY_NAMES[direction],
            zorder=3,
        )


def add_panel_label(ax, label, model_name):
    ax.text(
        0.50,
        0.94,
        f"({label})  {model_name}",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=16,
        fontweight="bold",
    )


def format_axis(ax):
    ax.grid(True, which="both", alpha=0.20, linewidth=0.6)
    ax.tick_params(labelsize=11, direction="out")
    for spine in ax.spines.values():
        spine.set_linewidth(0.9)


def main() -> None:
    attraction = pd.read_csv(ATTRACTION_RAMP)
    thermal = pd.read_csv(THERMAL_RAMP)

    needed_attraction = {"direction", "epsilon", "K", "K_sem", "C", "C_sem"}
    needed_thermal = {"direction", "temperature", "K", "K_sem", "C", "C_sem"}
    if missing := needed_attraction - set(attraction.columns):
        raise KeyError(f"Attraction-ramp table is missing: {sorted(missing)}")
    if missing := needed_thermal - set(thermal.columns):
        raise KeyError(f"Thermal-ramp table is missing: {sorted(missing)}")

    # The zero-attraction state is excluded from panels A--B as requested.
    attraction = attraction.loc[attraction["epsilon"] > 0].copy()

    plt.rcParams.update({"axes.labelsize": 14, "legend.fontsize": 11})
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 9.2), constrained_layout=True)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()

    # A: attraction ramp, mean degree.
    plot_ramps(ax_a, attraction, "epsilon", "K", "K_sem", ("up", "down"))
    ax_a.set_xlabel(r"attraction strength $\epsilon$")
    ax_a.set_ylabel(r"mean degree $K$")
    ax_a.legend(frameon=False, loc="lower right")
    add_panel_label(ax_a, "A", "Collapse model")

    # B: attraction ramp, clustering.
    plot_ramps(ax_b, attraction, "epsilon", "C", "C_sem", ("up", "down"))
    ax_b.set_xlabel(r"attraction strength $\epsilon$")
    ax_b.set_ylabel(r"clustering $C$")
    add_panel_label(ax_b, "B", "Collapse model")

    # C--D: thermal heating/cooling data.  The shaded interval is the
    # transition window used in the original thermal-ramp analysis.
    for ax in (ax_c, ax_d):
        ax.axvspan(1.6, 5.0, color="#1f77b4", alpha=0.10, linewidth=0, zorder=0)
        ax.set_xscale("log")
        ax.set_xlabel("temperature (reduced units)")

    plot_ramps(ax_c, thermal, "temperature", "K", "K_sem", ("heating", "cooling"))
    ax_c.set_ylabel(r"mean degree $K$")
    ax_c.legend(frameon=False, loc="upper right")
    add_panel_label(ax_c, "C", "Gō model")

    plot_ramps(ax_d, thermal, "temperature", "C", "C_sem", ("heating", "cooling"))
    ax_d.set_ylabel(r"clustering $C$")
    add_panel_label(ax_d, "D", "Gō model")

    for ax in axes.ravel():
        format_axis(ax)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for suffix, kwargs in (("png", {"dpi": 600}), ("pdf", {})):
        fig.savefig(
            OUTPUT_DIR / f"Figure_S1_ramp_comparison.{suffix}",
            bbox_inches="tight",
            facecolor="white",
            **kwargs,
        )

    print("Saved:")
    print(" ", OUTPUT_DIR / "Figure_S1_ramp_comparison.png")
    print(" ", OUTPUT_DIR / "Figure_S1_ramp_comparison.pdf")


if __name__ == "__main__":
    main()
