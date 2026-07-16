"""
04_generate_figure.py
By Carter Clinton, Ph.D.
=====================

Assembles the four-panel preliminary-data figure for the temporally paired
admixture-genomic design:

  A. T0/T1 study-design schematic.
  B. Analytical power vs. T0 sample size at fixed 2x coverage, one curve per
     true delta_p.
  C. Observed delta_p densities for neutral vs. selected loci (drift-vs-
     selection separability).
  D. African and European ancestry-tract decay vs. generations, each with a
     5th-95th percentile band and its analytical expectation.

Inputs:
  data/T0_T1_simulated_frequencies.csv
  data/power_grid.csv
  data/haplotype_decay.csv

Outputs:
  figures/preliminary_data_figure.png (300 dpi)
  figures/preliminary_data_figure.pdf
"""

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "figure.dpi": 150,
})

def panel_A(ax):
    """Schematic of T0/T1 design. UNCHANGED from the original."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 7)
    ax.axis("off")
    ax.text(5.0, 6.55, "Paired temporal design",
            ha="center", fontsize=9, weight="bold", color="#1f3a5f")
    ax.text(5.0, 6.0,
            "Direct measurement of allele-frequency change, ancestry-tract decay, and selection",
            ha="center", fontsize=7.4, color="#444")
    ax.add_patch(mpatches.FancyBboxPatch(
        (0.4, 1.5), 3.0, 2.8, boxstyle="round,pad=0.05",
        linewidth=1.2, edgecolor="#1f3a5f", facecolor="#cfe2f3"))
    ax.text(1.9, 3.9, "$T_0$ (ancestral)", ha="center", fontsize=9, weight="bold")
    ax.text(1.9, 3.0, "Hardscrabble /\nPleasant Grove\nburial soils",
            ha="center", fontsize=7.5)
    ax.text(1.9, 1.95, "~194 burials\nnon-destructive aDNA",
            ha="center", fontsize=7, style="italic", color="#333")
    ax.add_patch(mpatches.FancyBboxPatch(
        (6.6, 1.5), 3.0, 2.8, boxstyle="round,pad=0.05",
        linewidth=1.2, edgecolor="#5a1f1f", facecolor="#f4cccc"))
    ax.text(8.1, 3.9, "$T_1$ (descendant)", ha="center", fontsize=9, weight="bold")
    ax.text(8.1, 3.0, "Hillsborough\nlineage saliva\nwhole-genome seq",
            ha="center", fontsize=7.5)
    ax.text(8.1, 1.95, "63 enrolled\n11x mean coverage",
            ha="center", fontsize=7, style="italic", color="#333")
    ax.text(5.0, 5.15, "Admixture pulse\n(AFR + EUR sources)",
            ha="center", fontsize=7.2, color="#333")
    ax.annotate("", xy=(6.55, 2.9), xytext=(3.45, 2.9),
                arrowprops=dict(arrowstyle="->", color="#1f3a5f", lw=1.6))
    ax.annotate("", xy=(9.6, 0.65), xytext=(0.4, 0.65),
                arrowprops=dict(arrowstyle="->", color="#666", lw=1.0))
    ax.text(5.0, 0.20, "~16 generations (~400 y) of post-admixture evolution",
            ha="center", va="top", fontsize=7.5, color="#555")

def panel_B(ax, power_grid_csv):
    """Power curves vs. T0 sample size at 2x coverage, one curve per requested
    delta_p. delta_p values are matched exactly against the grid."""
    df = pd.read_csv(power_grid_csv)
    sub = df[df["coverage_T0"] == 2.0]
    alpha_used = float(sub["alpha"].iloc[0]) if "alpha" in sub.columns else 1e-3
    delta_values = [0.10, 0.15, 0.20, 0.25, 0.30]
    colors = plt.cm.viridis(np.linspace(0.10, 0.90, len(delta_values)))
    for dp, c in zip(delta_values, colors):
        # Exact grid match only (tolerance well under the 0.01 grid spacing).
        close = sub.loc[(sub["delta_p"] - dp).abs() < 1e-6]
        if close.empty:
            continue
        line = close.sort_values("n_T0")
        ax.plot(line["n_T0"], line["power"], marker="o", markersize=4,
                lw=1.6, color=c, label=f"$\\Delta p$ = {dp:.2f}")
    ax.axhline(0.80, color="#999", ls=":", lw=1.0)
    ax.text(11, 0.82, "80% power", color="#666", fontsize=7)
    ax.set_xlabel("$T_0$ sample size (n burials at $\\geq$2x)")
    ax.set_ylabel(f"Power at $\\alpha$ = {alpha_used:.0e} (FDR-adj for ~500 loci)")
    ax.set_title("B. Power vs. T$_0$ sample size", loc="left")
    ax.set_xlim(5, 105)
    ax.set_ylim(0, 1.04)
    ax.legend(title="True $\\Delta p$", loc="lower right", framealpha=0.95)
    ax.grid(True, ls=":", alpha=0.5)

def panel_C(ax, freqs_csv):
    """Drift-vs-selection separability: observed delta_p densities for neutral
    and selected loci, which share one source-frequency prior so that
    selection is the only systematic difference between them."""
    df = pd.read_csv(freqs_csv)
    neutral = df[df["category"] == "neutral"]["delta_obs"]
    selected = df[df["category"] == "selected"]["delta_obs"]
    bins = np.linspace(-0.6, 0.6, 41)
    ax.hist(neutral, bins=bins, alpha=0.7, color="#4a90c2",
            density=True, label=f"Neutral (n = {len(neutral)})")
    ax.hist(selected, bins=bins, alpha=0.7, color="#c0392b",
            density=True, label=f"Selected, s∈[.01,.05] (n = {len(selected)})")
    ax.axvline(0.0, color="#444", lw=0.8, ls="--")
    ax.set_xlabel("Observed $\\Delta p$ = $\\hat{p}_{T_1} - \\hat{p}_{T_0}$")
    ax.set_ylabel("Density")
    ax.set_title("C. Drift vs. selection separability", loc="left")
    # Note that both groups now share one prior (the fix for the confound).
    ax.text(0.02, 0.98, "shared source prior\n(selection is the only\nsystematic difference)",
            transform=ax.transAxes, fontsize=6.5, va="top", ha="left", color="#555")
    ax.legend(loc="upper right", framealpha=0.95)
    ax.grid(True, ls=":", alpha=0.5)

def panel_D(ax, decay_csv, alpha=0.80, interval_gen=16, chrom_length_M=3.0):
    """Ancestry-tract decay per ancestry: African (major) and European (minor)
    simulated mean tract lengths, each with a 5th-95th percentile band and its
    analytical expectation 1/((1-alpha)g) and 1/(alpha g).
    """
    df = pd.read_csv(decay_csv)
    x = df["generation"]

    # --- African (major) tracts ---
    ax.plot(x, df["afr_mean_cM"], "o-", color="#8e44ad", lw=1.6, markersize=3.5,
            label="African tract (sim. mean)")
    ax.fill_between(x, df["afr_p05_cM"], df["afr_p95_cM"],
                    color="#8e44ad", alpha=0.15)
    ax.plot(x, df["afr_expected_cM"], "--", color="#8e44ad", lw=1.0,
            label="African $1/((1-\\alpha)g)$")

    # --- European (minor) tracts ---
    ax.plot(x, df["eur_mean_cM"], "s-", color="#e67e22", lw=1.6, markersize=3.5,
            label="European tract (sim. mean)")
    ax.fill_between(x, df["eur_p05_cM"], df["eur_p95_cM"],
                    color="#e67e22", alpha=0.15)
    ax.plot(x, df["eur_expected_cM"], "--", color="#e67e22", lw=1.0,
            label="European $1/(\\alpha g)$")

    # T0 -> T1 interval marker (retained at generation 16). Label placed in
    # axis-relative coordinates near the bottom so it never collides with the
    # upper-right legend regardless of the log-y data range.
    ax.axvline(interval_gen, color="#c0392b", lw=1.0, ls=":")
    ax.text(interval_gen + 0.3, 0.06, "T$_0\\rightarrow$T$_1$ interval",
            transform=ax.get_xaxis_transform(), rotation=90,
            color="#c0392b", fontsize=7, va="bottom", ha="left")

    ax.set_xlabel("Generations post-admixture")
    ax.set_ylabel("Ancestry-tract length (cM)")
    ax.set_title(f"D. Ancestry-tract decay ($\\alpha$={alpha:g}, "
                 f"{chrom_length_M:g}-Morgan chrom.)", loc="left")
    ax.set_yscale("log")
    ax.legend(loc="upper right", framealpha=0.95, fontsize=6.5, ncol=1)
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.text(0.015, 0.03,
            f"finite-chromosome truncation biases means low at small g\n"
            f"(strongest for African tracts); see guide \u00a77a",
            transform=ax.transAxes, fontsize=6.0, va="bottom", ha="left",
            color="#777")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--freqs", type=str,
                        default="data/T0_T1_simulated_frequencies.csv")
    parser.add_argument("--power", type=str, default="data/power_grid.csv")
    parser.add_argument("--decay", type=str, default="data/haplotype_decay.csv")
    parser.add_argument("--alpha", type=float, default=0.80,
                        help="Alpha used in script 03 (for the Panel D title/theory).")
    parser.add_argument("--interval-gen", type=int, default=16,
                        help="Generation of the T0->T1 interval marker in Panel D.")
    parser.add_argument("--chrom-length-M", type=float, default=3.0,
                        help="Chromosome length (Morgans) used by script 03 for "
                             "the decay CSV; shown in the Panel D title.")
    parser.add_argument("--out-png", type=str,
                        default="figures/preliminary_data_figure.png")
    parser.add_argument("--out-pdf", type=str,
                        default="figures/preliminary_data_figure.pdf")
    args = parser.parse_args()

    fig, axes = plt.subplots(2, 2, figsize=(9.5, 7.4))
    axes[0, 0].set_title("A. T$_0$ / T$_1$ study design", loc="left")
    panel_A(axes[0, 0])
    panel_B(axes[0, 1], args.power)
    panel_C(axes[1, 0], args.freqs)
    panel_D(axes[1, 1], args.decay, alpha=args.alpha,
            interval_gen=args.interval_gen, chrom_length_M=args.chrom_length_M)

    fig.suptitle(
        "Preliminary simulation results: temporally paired "
        "admixture-genomic design for the Hillsborough Legacy Project",
        fontsize=10.0, weight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    out_png = Path(args.out_png)
    out_pdf = Path(args.out_pdf)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote figure to {out_png} and {out_pdf}")

if __name__ == "__main__":
    main()
