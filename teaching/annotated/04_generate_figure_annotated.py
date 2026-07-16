"""
04_generate_figure_annotated.py
===============================

ANNOTATED TEACHING COPY of scripts/04_generate_figure.py.

Every executable line is IDENTICAL to the original; only comments and
docstrings have been added, so this file is a drop-in replacement and
produces the same figure.

--------------------------------------------------------------------------
WHAT THIS SCRIPT DOES
--------------------------------------------------------------------------
It is the REPORTING layer. It reads the three CSVs written by scripts
01-03 and assembles a single four-panel summary figure:

    A  study-design schematic (hand-drawn, no data)
    B  power curves           (from data/power_grid.csv,   script 02)
    C  drift vs. selection    (from data/T0_T1_..._freq.csv, script 01)
    D  ancestry-tract decay   (from data/haplotype_decay.csv, script 03)

Run scripts 01-03 FIRST -- this script only reads their outputs, it does not
regenerate them. If a CSV is missing you'll get a FileNotFoundError.

--------------------------------------------------------------------------
HOW TO READ THE matplotlib PATTERN USED HERE
--------------------------------------------------------------------------
Each panel is a function that takes an `ax` (one subplot) and draws onto it.
main() creates a 2x2 grid of axes and hands one to each panel function. This
"one function per panel" structure is worth keeping: to change a panel you
edit exactly one function, and nothing else moves.

Original header follows:

04_generate_figure.py
By Carter Clinton, Ph.D.
=====================

Generates a four-panel preliminary-data figure for the MIRA Research
Strategy:

  Panel A: T0/T1 study design schematic.
  Panel B: Power to detect a true allele-frequency change Δp as a function
           of T0 sample size, at fixed T0 coverage = 2x, T1 = 63 individuals
           at 11x. Curves at multiple Δp values.
  Panel C: Distribution of simulated observed Δp under neutral drift versus
           under positive selection, showing separability.
  Panel D: Ancestry-tract decay across 20 generations, with the empirical
           1/g expectation overlaid.

Outputs:
  figures/preliminary_data_figure.png  (300 dpi)
  figures/preliminary_data_figure.pdf
"""

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

# Global style: fonts, sizes, base dpi. Set once here so every panel inherits
# a consistent look. (The saved PNG is re-rendered at 300 dpi in main();
# this figure.dpi=150 only affects interactive/preview rendering.)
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
    """Schematic of T0/T1 design.

    Pure annotation art -- no data is read. It draws two rounded boxes (T0
    ancestral, T1 descendant), an arrow for the admixture pulse, and a time
    axis. Coordinates are in a fixed 10 x 7 canvas set by set_xlim/set_ylim;
    every text/box position is hand-placed in those units. axis("off") hides
    the axes so it reads as a diagram, not a plot.

    NOTE (consistency): the "~194 burials" and "63 enrolled / 11x" figures and
    the "~10 generations" caption are HARD-CODED strings here. If your design
    numbers change, edit them in this function -- they are not pulled from the
    data or the CLI. The "~10 generations" here also conflicts with the
    generation-16 marker drawn in panel_D and with docs/parameters.md (16).
    See companion guide, "Known inconsistencies", items 1 and 3.
    """
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 7)
    ax.axis("off")

    # Top caption
    ax.text(5.0, 6.55, "Paired temporal design",
            ha="center", fontsize=9, weight="bold", color="#1f3a5f")
    ax.text(5.0, 6.0,
            "Direct measurement of allele-frequency change, ancestry-tract decay, and selection",
            ha="center", fontsize=7.4, color="#444")

    # T0 box (lower-left) -- ancestral cohort.
    ax.add_patch(mpatches.FancyBboxPatch(
        (0.4, 1.5), 3.0, 2.8, boxstyle="round,pad=0.05",
        linewidth=1.2, edgecolor="#1f3a5f", facecolor="#cfe2f3"))
    ax.text(1.9, 3.9, "$T_0$ (ancestral)",
            ha="center", fontsize=9, weight="bold")
    ax.text(1.9, 3.0, "Hardscrabble /\nPleasant Grove\nburial soils",
            ha="center", fontsize=7.5)
    ax.text(1.9, 1.95, "~194 burials\nnon-destructive aDNA",
            ha="center", fontsize=7, style="italic", color="#333")

    # T1 box (lower-right) -- descendant cohort.
    ax.add_patch(mpatches.FancyBboxPatch(
        (6.6, 1.5), 3.0, 2.8, boxstyle="round,pad=0.05",
        linewidth=1.2, edgecolor="#5a1f1f", facecolor="#f4cccc"))
    ax.text(8.1, 3.9, "$T_1$ (descendant)",
            ha="center", fontsize=9, weight="bold")
    ax.text(8.1, 3.0, "Hillsborough\nlineage saliva\nwhole-genome seq",
            ha="center", fontsize=7.5)
    ax.text(8.1, 1.95, "63 enrolled\n11x mean coverage",
            ha="center", fontsize=7, style="italic", color="#333")

    # Admixture pulse label, above arrow
    ax.text(5.0, 5.15, "Admixture pulse\n(AFR + EUR sources)",
            ha="center", fontsize=7.2, color="#333")

    # Arrow connecting the two boxes (T0 -> T1)
    ax.annotate("", xy=(6.55, 2.9), xytext=(3.45, 2.9),
                arrowprops=dict(arrowstyle="->", color="#1f3a5f", lw=1.6))

    # Time axis below
    ax.annotate("", xy=(9.6, 0.65), xytext=(0.4, 0.65),
                arrowprops=dict(arrowstyle="->", color="#666", lw=1.0))
    ax.text(5.0, 0.20, "~10 generations of post-admixture evolution",
            ha="center", va="top", fontsize=7.5, color="#555")


def panel_B(ax, power_grid_csv):
    """Power curves: fraction of true Δp detected as significant at α=5e-5
    as a function of T0 sample size, at fixed coverage_T0 = 2x.

    Reads the power grid, filters to coverage_T0 == 2x, then plots one curve
    per requested Δp value: power (y) vs. T0 sample size (x).
    """
    df = pd.read_csv(power_grid_csv)
    sub = df[df["coverage_T0"] == 2.0]

    # Pull the alpha actually used from the CSV so the axis label is honest.
    alpha_used = float(sub["alpha"].iloc[0]) if "alpha" in sub.columns else 1e-3

    # The Δp values we want curves for.
    delta_values = [0.10, 0.15, 0.20, 0.25, 0.30]
    colors = plt.cm.viridis(np.linspace(0.10, 0.90, len(delta_values)))

    for dp, c in zip(delta_values, colors):
        # First try an EXACT match to a grid Δp (tolerance 1e-6).
        close = sub.loc[(sub["delta_p"] - dp).abs() < 1e-6]
        if close.empty:
            # ---------------------------------------------------------------
            # FALLBACK / BUG SOURCE: if the exact Δp isn't on the grid (which
            # happens for 0.15 and 0.25, since script 02's grid is 0.02, 0.04,
            # ..., 0.40), match anything within 0.011. But 0.011 is WIDER than
            # the 0.02 grid spacing on one side, so for 0.15 it matches BOTH
            # 0.14 and 0.16, and for 0.25 it matches BOTH 0.24 and 0.26. Two
            # Δp levels then get interleaved into one "curve", producing the
            # zig-zag staircase you see on those two lines.
            #
            # FIXES (pick one):
            #   * make the grids agree: use np.arange(0.01, 0.41, 0.01) in
            #     script 02, OR set delta_values here to on-grid values only
            #     (0.10, 0.20, 0.30, ...); OR
            #   * tighten this tolerance below the grid half-spacing (<0.01)
            #     so a missing Δp is simply skipped instead of double-matched.
            # See companion guide, "Known inconsistencies", item 4.
            # ---------------------------------------------------------------
            close = sub.loc[(sub["delta_p"] - dp).abs() < 0.011]
        if close.empty:
            continue
        line = close.sort_values("n_T0")
        ax.plot(line["n_T0"], line["power"], marker="o", markersize=4,
                lw=1.6, color=c, label=f"$\\Delta p$ = {dp:.2f}")

    # 80%-power reference line -- the conventional design target.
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
    """Distribution of observed Δp under neutral vs selected loci.

    Reads the per-locus CSV from script 01 and overlays two density
    histograms of delta_obs: neutral (should center on 0) vs selected
    (should be shifted positive). Visual separation = the design can tell
    drift from selection. Overlap = it cannot, at these parameters.
    """
    df = pd.read_csv(freqs_csv)
    neutral = df[df["category"] == "neutral"]["delta_obs"]
    selected = df[df["category"] == "selected"]["delta_obs"]

    # Shared bins so the two histograms are directly comparable.
    bins = np.linspace(-0.6, 0.6, 41)
    # density=True normalizes each histogram to unit area, so the two groups
    # are comparable despite very different counts (4000 vs 200).
    ax.hist(neutral, bins=bins, alpha=0.7, color="#4a90c2",
            density=True, label=f"Neutral (n = {len(neutral)})")
    ax.hist(selected, bins=bins, alpha=0.7, color="#c0392b",
            density=True, label=f"Selected, s∈[.01,.05] (n = {len(selected)})")
    ax.axvline(0.0, color="#444", lw=0.8, ls="--")  # no-change reference
    ax.set_xlabel("Observed $\\Delta p$ = $\\hat{p}_{T_1} - \\hat{p}_{T_0}$")
    ax.set_ylabel("Density")
    ax.set_title("C. Drift vs. selection separability",  loc="left")
    ax.legend(loc="upper left", framealpha=0.95)
    ax.grid(True, ls=":", alpha=0.5)


def panel_D(ax, decay_csv):
    """Ancestry-tract decay vs 1/g expectation.

    Reads the decay CSV from script 03 and plots simulated mean tract length
    (points), the simulated-to-95th-percentile band (shaded), and the 1/g
    theory curve (dashed). Log y-axis because tract length falls off roughly
    geometrically. Close tracking of points to the dashed line validates the
    estimator.
    """
    df = pd.read_csv(decay_csv)
    ax.plot(df["generation"], df["mean_tract_length_cM"], "o-",
            color="#27632a", lw=1.6, label="Simulated mean tract length")
    ax.fill_between(df["generation"], df["mean_tract_length_cM"],
                    df["p95_tract_length_cM"], color="#27632a", alpha=0.18,
                    label="Simulated 95th percentile band")
    ax.plot(df["generation"], df["expected_1_over_g_cM"], "k--", lw=1.0,
            label="Expected 1/g (theory)")

    # NOTE (consistency): the T0->T1 interval marker is HARD-CODED at
    # generation 16, matching docs/parameters.md but NOT the "~10 generations"
    # caption in panel_A or the --generations=10 code default. If you change
    # the interval, update this "16" (and the panel_A caption) by hand -- it is
    # not read from the data or CLI. See companion guide, "Known
    # inconsistencies", items 1 and 3.
    ax.axvline(16, color="#c0392b", lw=1.0, ls=":")
    ax.text(16.5, 70, "T$_0\\rightarrow$T$_1$\ninterval",
            color="#c0392b", fontsize=7, va="top")
    ax.set_xlabel("Generations post-admixture")
    ax.set_ylabel("Ancestry-tract length (cM)")
    ax.set_title("D. Ancestry-tract decay over 20 generations", loc="left")
    ax.set_yscale("log")   # geometric decay reads as a straight-ish line here
    ax.legend(loc="upper right", framealpha=0.95)
    ax.grid(True, which="both", ls=":", alpha=0.5)


def main():
    parser = argparse.ArgumentParser()
    # These default paths must match the --out paths of scripts 01-03.
    parser.add_argument("--freqs", type=str,
                        default="data/T0_T1_simulated_frequencies.csv")
    parser.add_argument("--power", type=str, default="data/power_grid.csv")
    parser.add_argument("--decay", type=str, default="data/haplotype_decay.csv")
    parser.add_argument("--out-png", type=str,
                        default="figures/preliminary_data_figure.png")
    parser.add_argument("--out-pdf", type=str,
                        default="figures/preliminary_data_figure.pdf")
    args = parser.parse_args()

    # 2x2 grid of subplots; figsize is in inches.
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 7.4))

    # Panel A's title is set here (the others set their own titles internally).
    axes[0, 0].set_title("A. T$_0$ / T$_1$ study design", loc="left")
    panel_A(axes[0, 0])
    panel_B(axes[0, 1], args.power)
    panel_C(axes[1, 0], args.freqs)
    panel_D(axes[1, 1], args.decay)

    fig.suptitle(
        "Preliminary simulation results: temporally paired admixture-genomic "
        "design for the Hillsborough Legacy Project",
        fontsize=10.5, weight="bold", y=0.995,
    )
    # tight_layout with a top margin reserved for the suptitle.
    fig.tight_layout(rect=[0, 0, 1, 0.96])

    out_png = Path(args.out_png)
    out_pdf = Path(args.out_pdf)
    out_png.parent.mkdir(parents=True, exist_ok=True)  # create figures/ if needed
    # Save raster (300 dpi, for slides/preview) AND vector PDF (for print).
    # NOTE: uses fig.savefig (bound to THIS figure), not plt.savefig -- correct
    # practice, especially if you ever render more than one figure in a run.
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote figure to {out_png} and {out_pdf}")


if __name__ == "__main__":
    main()
