"""Regenerate the three-panel mdCATH global-response supplementary figure."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SUMMARY_FILE = ROOT / "data/mdcath_811.csv"
FIGURE_DIR = ROOT / "reproduced"


def main() -> None:
    all_domain_statistics = pd.read_csv(SUMMARY_FILE)
    all_domain_statistics = all_domain_statistics.rename(columns={"num_residues_y": "num_residues"})
    plot_data = (
        all_domain_statistics.replace([np.inf, -np.inf], np.nan)
        .dropna(
            subset=["relative_C_to_K_change", "K_span", "C_span", "num_residues"]
        )
        .copy()
    )
    response = plot_data["relative_C_to_K_change"].to_numpy(float)

    plt.close("all")
    plt.rcParams["axes.labelsize"] = 16
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.7))
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.18, top=0.95, wspace=0.34)
    ax_a, ax_b, ax_c = axes

    upper_hist_limit = max(1.0, np.nanpercentile(response, 99.5))
    ax_a.hist(response[response <= upper_hist_limit], bins=18, color="0.45", edgecolor="black", linewidth=0.55)
    ax_a.set_xlabel(r"$(\Delta C/\overline{C})/(\Delta K/\overline{K})$")
    ax_a.set_ylabel("number of domains")
    ax_a.set_xlim(0, upper_hist_limit)
    ax_a.grid(True, alpha=0.20, linewidth=0.6)
    ax_a.text(0.84, 0.94, "(A)", transform=ax_a.transAxes, ha="left", va="top", fontsize=20, fontweight="bold")

    ax_b.scatter(plot_data["K_span"], plot_data["C_span"], s=16, facecolor="0.35", edgecolor="0.15", linewidth=0.25, alpha=0.55, rasterized=True)
    ax_b.set_xlabel(r"$\Delta K$")
    ax_b.set_ylabel(r"$\Delta C$")
    ax_b.set_xlim(left=0)
    ax_b.set_ylim(bottom=0)
    ax_b.grid(True, alpha=0.20, linewidth=0.6)
    ax_b.text(0.04, 0.94, "(B)", transform=ax_b.transAxes, ha="left", va="top", fontsize=20, fontweight="bold")

    ax_c.scatter(plot_data["num_residues"], plot_data["relative_C_to_K_change"], s=16, facecolor="0.35", edgecolor="0.15", linewidth=0.25, alpha=0.55, rasterized=True)
    ax_c.set_xlabel("number of residues")
    ax_c.set_ylabel(r"$(\Delta C/\overline{C})/(\Delta K/\overline{K})$")
    ax_c.set_xlim(left=0)
    ax_c.set_ylim(bottom=0)
    ax_c.grid(True, alpha=0.20, linewidth=0.6)
    ax_c.text(0.84, 0.94, "(C)", transform=ax_c.transAxes, ha="left", va="top", fontsize=20, fontweight="bold")

    for ax in axes:
        ax.tick_params(axis="both", labelsize=9, direction="out")
        for spine in ax.spines.values():
            spine.set_linewidth(0.8)

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    for suffix, kwargs in (("png", {"dpi": 600}), ("pdf", {})):
        fig.savefig(FIGURE_DIR / f"Figure_S5_mdCATH_global_response.{suffix}", bbox_inches="tight", facecolor="white", **kwargs)

    print(f"Domains plotted: {len(plot_data):,}")


if __name__ == "__main__":
    main()
