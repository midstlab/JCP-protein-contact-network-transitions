"""Non-saving Figure 3 trial layout used from the revised notebook."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, LogNorm
from matplotlib.ticker import MultipleLocator, LogLocator
from mpl_toolkits.axes_grid1.inset_locator import inset_axes


def _hill_mixture_curve(k, parameters):
    """Evaluate the fitted Hill mixture outside the sampled Gō K range."""
    c_inf, delta_c, k0, kf, n = parameters
    k = np.asarray(k, dtype=float)
    c_regular = 3.0 * (k - 2.0) / (4.0 * (k - 1.0))
    lam = k**n / (kf**n + k**n)
    c_small_world = c_inf + delta_c * np.exp(-(k - kf) / k0)
    return (1.0 - lam) * c_regular + lam * c_small_world


def draw_figure3_trial(collapse_summary, collapse_samples, go_summary, go_samples,
                       collapse_result, go_result, folding_t_min=2.0,
                       folding_t_max=4.0):
    """Draw the reference Figure-3 layout, with the new chi panel in (b).

    Deliberately displays only: this trial helper never creates directories or
    writes image/PDF files.
    """
    plt.rcParams.update({"figure.dpi": 180, "font.size": 9.5,
                         "axes.labelsize": 9.5, "axes.linewidth": 0.8,
                         "xtick.direction": "out", "ytick.direction": "out",
                         "mathtext.fontset": "dejavusans"})
    collapse_norm = Normalize(collapse_summary.epsilon.min(), collapse_summary.epsilon.max())
    t_min = min(go_summary.temperature.min(), go_samples.temperature.min())
    t_max = max(go_summary.temperature.max(), go_samples.temperature.max())
    go_norm = LogNorm(t_min, t_max)

    fig = plt.figure(figsize=(7.4, 6.25))
    outer = fig.add_gridspec(2, 3, width_ratios=[1.12, .045, 1.00],
                             height_ratios=[1.00, 1.08], left=.095, right=.975,
                             bottom=.085, top=.965, wspace=.40, hspace=.40)
    ax_a, cax_a, ax_b = (fig.add_subplot(outer[0, 0]), fig.add_subplot(outer[0, 1]),
                         fig.add_subplot(outer[0, 2]))
    ax_c, cax_c = fig.add_subplot(outer[1, 0]), fig.add_subplot(outer[1, 1])
    dgrid = outer[1, 2].subgridspec(2, 2, wspace=.28, hspace=.25)
    ax_q, ax_k = fig.add_subplot(dgrid[0, 0]), fig.add_subplot(dgrid[0, 1])
    ax_ct, ax_rg = fig.add_subplot(dgrid[1, 0]), fig.add_subplot(dgrid[1, 1])

    # (a) The reference visual treatment, with the new fit driving the curve.
    r = collapse_result
    ax_a.plot(r["K_grid"], r["C_mix"], lw=1.8, zorder=2)
    ax_a.errorbar(collapse_summary.K, collapse_summary.C, xerr=collapse_summary.K_sem,
                  yerr=collapse_summary.C_sem, fmt="none", ecolor=".35",
                  elinewidth=.75, capsize=2, capthick=.75, zorder=3)
    sc_a = ax_a.scatter(collapse_summary.K, collapse_summary.C, c=collapse_summary.epsilon,
                        cmap="viridis", norm=collapse_norm, s=27, edgecolor="black",
                        linewidth=.45, zorder=4)
    ax_a.axvline(r["K_turn"], ls=":", lw=1, color=".30")
    ax_a.text(r["K_turn"]-.10, .35+.45*(.60-.35), "collapse", rotation=90,
              ha="right", va="bottom", fontsize=10)
    ax_a.text(.63, .95, rf"$R^2={r['R2']:.2f}$", transform=ax_a.transAxes,
              ha="left", va="top", fontsize=12)
    ax_a.set(xlim=(2, 12), ylim=(.35, .60), xlabel=r"network mean degree $K$",
             ylabel=r"clustering coefficient $C$")
    ax_a.grid(True, alpha=.18, linewidth=.6)
    a_in = inset_axes(ax_a, width="43%", height="41%", loc="lower right", borderpad=1.15,
                      bbox_to_anchor=(0, .10, 1, .90), bbox_transform=ax_a.transAxes)
    a_in.scatter(collapse_samples.K, collapse_samples.C, c=collapse_samples.epsilon,
                 cmap="viridis", norm=collapse_norm, s=2.3, alpha=.28, linewidth=0,
                 rasterized=True)
    a_in.set(xlim=(2, 12), ylim=(.20, .65), xlabel=r"$K$", ylabel=r"$C$")
    a_in.tick_params(axis="both", labelsize=5.8, pad=1); a_in.grid(True, alpha=.13, linewidth=.45)
    cb_a = fig.colorbar(sc_a, cax=cax_a); p = cax_a.get_position()
    cax_a.set_position([p.x0-.070, p.y0, p.width, p.height])
    cb_a.set_label(r"attraction strength $\epsilon$", fontsize=8, labelpad=4)
    cb_a.ax.tick_params(labelsize=7)

    # (b) New response quantity; lambda is deliberately an inset, not a co-equal axis.
    k = r["K_grid"]; chi = r["chi_CK"]
    ax_b.plot(k, chi, lw=1.8, color="tab:blue")
    ax_b.axhline(0, color=".45", lw=.75); ax_b.axvline(r["popt"][3], color=".30", lw=1, ls=":")
    ax_b.set(xlim=(2, 12), ylim=(-.2, 1.2), xlabel=r"network mean degree $K$",
             ylabel=r"$\chi_{CK}=d\ln C/d\ln K$")
    ax_b.yaxis.labelpad = 0
    ax_b.grid(True, alpha=.18, linewidth=.6)
    b_in = inset_axes(ax_b, width="42%", height="40%", loc="upper right", borderpad=1.1)
    b_in.plot(k, r["lambda_"], lw=1.35, color="tab:blue")
    b_in.axvline(r["popt"][3], color=".35", lw=.65, ls=":")
    b_in.axhline(.5, color=".35", lw=.55, ls=":")
    b_in.set(xlim=(2, 12), ylim=(0, 1.05), xlabel=r"$K$", ylabel=r"$\lambda$")
    b_in.tick_params(axis="both", labelsize=5.8, pad=1); b_in.grid(True, alpha=.13, linewidth=.45)

    # (c) Same reference design, supplied by the new Gō fit.
    r = go_result
    # Extend to the regular-network limit so the curve reaches the x-axis,
    # matching panel (a), rather than starting at the first sampled Gō point.
    k_go_line = np.linspace(2.01, r["K_grid"].max(), 5000)
    ax_c.plot(k_go_line, _hill_mixture_curve(k_go_line, r["popt"]), lw=1.8, zorder=2)
    ax_c.errorbar(go_summary.K, go_summary.C, xerr=go_summary.K_sem, yerr=go_summary.C_sem,
                  fmt="none", ecolor=".35", elinewidth=.75, capsize=2, capthick=.75, zorder=3)
    sc_c = ax_c.scatter(go_summary.K, go_summary.C, c=go_summary.temperature, cmap="viridis_r",
                        norm=go_norm, s=27, edgecolor="black", linewidth=.45, zorder=4)
    ax_c.axvline(r["K_turn"], color=".30", lw=1, ls=":")
    ax_c.text(r["K_turn"]-.10, .20+.08*(.65-.20), "folding", rotation=90,
              ha="right", va="bottom", fontsize=10)
    ax_c.text(.63, .95, rf"$R^2_{{\mathrm{{all}}}}={r['R2_all']:.2f}$", transform=ax_c.transAxes,
              ha="left", va="top", fontsize=12)
    ax_c.set(xlim=(2, 12), ylim=(.20, .65), xlabel=r"network mean degree $K$",
             ylabel=r"clustering coefficient $C$")
    ax_c.grid(True, alpha=.18, linewidth=.6)
    c_in = inset_axes(ax_c, width="43%", height="41%", loc="lower right", borderpad=1.15,
                      bbox_to_anchor=(0, .10, 1, .90), bbox_transform=ax_c.transAxes)
    c_in.scatter(go_samples.K, go_samples.C, c=go_samples.temperature, cmap="viridis_r",
                 norm=go_norm, s=2.3, alpha=.28, linewidth=0, rasterized=True)
    c_in.set(xlim=(2, 12), ylim=(.15, .69), xlabel=r"$K$", ylabel=r"$C$")
    c_in.tick_params(axis="both", labelsize=5.8, pad=1); c_in.grid(True, alpha=.13, linewidth=.45)
    cb_c = fig.colorbar(sc_c, cax=cax_c); p = cax_c.get_position()
    cax_c.set_position([p.x0-.070, p.y0, p.width, p.height])
    cb_c.set_label(r"temperature $T$", fontsize=8, labelpad=4); cb_c.ax.tick_params(labelsize=7)
    cb_c.locator = LogLocator(base=10, subs=(1., 2., 5.)); cb_c.update_ticks()

    # (d) Preserve the reference four-observable block.
    sg = go_summary.sort_values("temperature")
    for ax, col, sem, symbol in [(ax_q,"Q","Q_sem",r"$Q$"), (ax_k,"K","K_sem",r"$K$"),
                                 (ax_ct,"C","C_sem",r"$C$"), (ax_rg,"Rg","Rg_sem",r"$R_g$")]:
        ax.axvspan(folding_t_min, folding_t_max, color="C0", alpha=.12, linewidth=0, zorder=0)
        ax.errorbar(sg.temperature, sg[col], yerr=sg[sem], fmt="o-", ms=3.2, color="C0",
                    markeredgecolor="black", markeredgewidth=.35, ecolor=".38", elinewidth=.65,
                    capsize=1.7, lw=1.15, zorder=3)
        ax.set_xscale("log"); ax.grid(True, alpha=.18, linewidth=.5)
        ax.text(.88, .94, symbol, transform=ax.transAxes, ha="right", va="top", fontsize=10.5)
        ax.tick_params(axis="both", labelsize=6.7, pad=1.5)
    ax_ct.set_xlabel(r"temperature $T$"); ax_rg.set_xlabel(r"temperature $T$")
    ax_q.tick_params(axis="x", labelbottom=False); ax_k.tick_params(axis="x", labelbottom=False)
    ax_q.yaxis.set_major_locator(MultipleLocator(.2)); ax_ct.yaxis.set_major_locator(MultipleLocator(.05))
    for ax, label in [(ax_a,"(A)"), (ax_b,"(B)"), (ax_c,"(C)")]:
        ax.text(-.18, 1.04, label, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
    ax_q.text(-.28, 1.13, "(D)", transform=ax_q.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom")
    fig.text(-.022, .735, "Collapse model", rotation=90, ha="center", va="center", fontsize=12, fontweight="bold")
    fig.text(-.022, .285, r"G$\bar{\mathrm{o}}$ model", rotation=90, ha="center", va="center", fontsize=12, fontweight="bold")
    for ax in [ax_a, ax_b, ax_c, ax_q, ax_k, ax_ct, ax_rg, a_in, b_in, c_in]:
        for spine in ax.spines.values(): spine.set_linewidth(.75)
    return fig
