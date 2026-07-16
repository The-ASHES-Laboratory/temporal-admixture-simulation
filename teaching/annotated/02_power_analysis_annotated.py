"""
02_power_analysis_annotated.py
==============================

ANNOTATED TEACHING COPY of scripts/02_power_analysis.py.

Every executable line is IDENTICAL to the original; only comments and
docstrings have been added, so this file is a drop-in replacement.

--------------------------------------------------------------------------
WHAT THIS SCRIPT DOES
--------------------------------------------------------------------------
Script 01 SIMULATED data. This script does something different: it answers,
ANALYTICALLY (no simulation loop over loci), the design question --

  "Given n ancient samples at coverage c, how large a true allele-frequency
   change Δp could we actually DETECT as statistically significant?"

It sweeps a grid of (T0 sample size) x (T0 coverage) x (true Δp) and reports
the statistical POWER at each grid point -- the probability of calling a
locus significant when the shift is real. Output feeds Panel B.

--------------------------------------------------------------------------
THE STATISTICAL IDEA (why this is "analytical", not simulated)
--------------------------------------------------------------------------
Instead of simulating thousands of loci and counting how many clear a
threshold, we write the variance of the observed Δp in closed form and use
the normal approximation. The observed Δp between T0 and T1 has three
independent variance contributions that ADD:

   Var(Δp_observed)  =  Var(drift)              [real evolutionary change]
                      + Var(T0 sampling+error)  [noise measuring the ancient pool]
                      + Var(T1 sampling+error)  [noise measuring the modern pool]

Under the NULL (no true shift beyond drift) the observed Δp is ~Normal(0, that
variance). A locus is "significant" if |Δp| exceeds the two-sided critical
value at level alpha. POWER is then the probability that a locus with a REAL
shift of size Δp lands beyond that critical value. All of that is a couple of
normal CDFs -- fast, and smooth enough to grid finely.

Original header follows:

02_power_analysis.py
By Carter Clinton, Ph.D.
====================

Computes statistical power to detect a true allele-frequency shift between
T0 and T1 as a function of:

  - T0 sample size (number of burials with usable endogenous coverage)
  - T0 mean per-site coverage
  - True allele-frequency difference (delta_p)

The test statistic is an FST-based temporal differentiation z-score against
a neutral drift null derived analytically from the variance of Wright-
Fisher drift over `generations` (default: 10, approximately 250 years at a
25-year generation time) at Ne = 8000, plus sampling variance appropriate
to the (n, coverage) combination. Reported power is at the specified
alpha threshold (default: alpha = 1e-3, an FDR-style threshold for ~500
curated loci).

Outputs:
  data/power_grid.csv
"""

import argparse
import numpy as np
import pandas as pd
from scipy.stats import norm     # norm.ppf = inverse CDF; norm.cdf = CDF
from pathlib import Path

# Seeded generator kept for parity with the other scripts. NOTE: this script
# is essentially deterministic anyway -- it evaluates formulas on a fixed
# grid and never actually draws random numbers. The RNG is here for
# consistency, not because the power calculation is stochastic.
RNG = np.random.default_rng(20260514)


def sampling_variance(p, n, coverage):
    """Variance of observed allele frequency for n diploid individuals
    sequenced to per-site coverage `coverage`. Mixes binomial sampling
    variance with read-call error inflation at low coverage.

    ----------------------------------------------------------------------
    This is the closed-form counterpart to sample_frequency() in script 01.
    Same three coverage regimes, but here we return the VARIANCE of the
    estimate rather than a random draw:

      >= 10x : pure binomial sampling variance, p(1-p)/(2n).
      1-10x  : binomial variance PLUS an error-inflation term eps(1-eps)/(2n),
               with the same eps ramp (1% at 10x -> 6% at 1x) as script 01.
      < 1x   : pseudo-haploid, so denominator is n (not 2n) and eps = 10%.

    Smaller n or lower coverage => larger variance => harder to detect a
    given Δp => lower power. This function is the engine behind that.
    """
    n_haps = 2 * n
    if coverage >= 10:
        return p * (1 - p) / n_haps
    elif coverage >= 1:
        eps = 0.01 + 0.05 * (10 - coverage) / 9.0
        return (p * (1 - p) / n_haps) + eps * (1 - eps) / n_haps
    else:
        eps = 0.10
        return (p * (1 - p) / n) + eps * (1 - eps) / n


def drift_variance(p0, Ne, generations):
    """Approximate variance of allele frequency after `generations` of WF
    drift starting at p0 with effective size Ne.

    ----------------------------------------------------------------------
    Standard closed form for the variance accumulated by Wright-Fisher drift:

        Var = p0*(1-p0) * [ 1 - (1 - 1/(2Ne))^generations ]

    Read it as: the maximum possible variance p0(1-p0), scaled by how much of
    it drift has had time to build up. Few generations or huge Ne -> the
    bracket is ~0 -> little drift. Many generations or small Ne -> the bracket
    approaches 1 -> drift variance saturates near p0(1-p0).

    This is the "expected evolutionary wobble" that any real signal must be
    distinguished FROM -- it sets the null spread of Δp.
    """
    # Var = p0*(1-p0) * (1 - (1 - 1/(2Ne))^generations)
    factor = 1.0 - (1.0 - 1.0 / (2.0 * Ne)) ** generations
    return p0 * (1.0 - p0) * factor


def power_for_delta(
    delta_true,
    p_mean,
    Ne,
    generations,
    n_T0,
    coverage_T0,
    n_T1,
    coverage_T1,
    alpha,
):
    """Power to detect a true allele-frequency change `delta_true` at
    significance threshold alpha, two-sided.

    ----------------------------------------------------------------------
    Step by step:
      1. Assemble the null variance of observed Δp = drift + T0 noise + T1 noise.
      2. Turn alpha into a critical Δp value (`crit`): the smallest |Δp| that
         counts as significant, via the two-sided normal quantile.
      3. Power = P(|observed Δp| > crit | true shift = delta_true), computed as
         the normal mass beyond +crit plus the (tiny) mass beyond -crit.
    """
    # (1) Null variance = the three independent contributions, added.
    var_drift = drift_variance(p_mean, Ne, generations)
    var_T0_sample = sampling_variance(p_mean, n_T0, coverage_T0)
    var_T1_sample = sampling_variance(p_mean, n_T1, coverage_T1)
    var_obs_under_null = var_drift + var_T0_sample + var_T1_sample
    sd_obs = np.sqrt(var_obs_under_null)

    # (2) Critical value: norm.ppf(1 - alpha/2) is the two-sided z multiplier
    # (e.g. ~1.96 at alpha=0.05); times sd_obs gives the Δp cutoff.
    crit = norm.ppf(1.0 - alpha / 2.0) * sd_obs

    # (3) Power under the alternative. The observed Δp is centered on
    # delta_true with (approximately) the same spread sd_obs. z_alt_pos is how
    # many SDs the upper cutoff sits below the true mean; z_alt_neg captures the
    # negligible chance of a real positive shift being flagged on the LEFT tail.
    #
    # SIMPLIFYING ASSUMPTION (stated in the original comment): the alternative
    # is given the same variance as the null ("small-shift assumption"). This
    # keeps the formula to two CDFs. For large Δp it slightly understates the
    # true alternative variance, but that regime is already at power ~1.
    z_alt_pos = (delta_true - crit) / sd_obs
    z_alt_neg = (-delta_true - crit) / sd_obs
    power = norm.cdf(z_alt_pos) + norm.cdf(z_alt_neg)

    # Clip guards against tiny numerical overshoot outside [0, 1].
    return float(np.clip(power, 0.0, 1.0))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--Ne", type=int, default=8000)
    parser.add_argument("--generations", type=int, default=10,
                        help="Generations post-admixture (T0 to T1 interval)")
    parser.add_argument("--alpha", type=float, default=5e-5,
                        help="Per-test significance for power calc")
    # NOTE (consistency): the ACTUAL code default is alpha = 5e-5, but both
    # this script's own module docstring AND the README say the default is
    # 1e-3. They disagree. 5e-5 is the value that actually runs and that the
    # figure's Panel B label reports. Set --alpha explicitly for any reported
    # run. See companion guide, "Known inconsistencies", item 2.
    parser.add_argument("--p-mean", type=float, default=0.30,
                        help="Reference baseline frequency for variance calc")
    parser.add_argument("--n-T1", type=int, default=63)
    parser.add_argument("--coverage-T1", type=float, default=11.0)
    parser.add_argument("--out", type=str, default="data/power_grid.csv")
    args = parser.parse_args()

    # ----------------------------------------------------------------------
    # THE GRID. Power is evaluated at every combination of these three axes.
    # ----------------------------------------------------------------------
    # deltas: true Δp from 0.02 to 0.40 in steps of 0.02.
    #   IMPORTANT: this grid contains 0.02, 0.04, ..., 0.40 -- so it hits the
    #   EVEN hundredths only. Panel B in script 04 tries to draw curves at
    #   Δp = 0.15 and 0.25, which are NOT on this grid. That mismatch is the
    #   source of the "staircase" artifact on two of the Panel B curves. If
    #   you want clean curves at 0.15/0.25, change this to
    #   np.arange(0.01, 0.41, 0.01) or edit the delta list in script 04.
    #   See companion guide, "Known inconsistencies", item 4.
    deltas = np.arange(0.02, 0.41, 0.02)
    n_T0_grid = [10, 20, 30, 40, 50, 75, 100]      # ancient sample sizes
    coverage_T0_grid = [0.5, 1.0, 2.0, 4.0, 8.0]   # ancient coverages (x)

    # Triple loop: one row per (n_T0, coverage_T0, delta_p) combination.
    rows = []
    for n_T0 in n_T0_grid:
        for cov_T0 in coverage_T0_grid:
            for dp in deltas:
                pwr = power_for_delta(
                    delta_true=dp,
                    p_mean=args.p_mean,
                    Ne=args.Ne,
                    generations=args.generations,
                    n_T0=n_T0,
                    coverage_T0=cov_T0,
                    n_T1=args.n_T1,
                    coverage_T1=args.coverage_T1,
                    alpha=args.alpha,
                )
                rows.append({
                    "n_T0": n_T0, "coverage_T0": cov_T0,
                    "delta_p": dp, "power": pwr,
                    "alpha": args.alpha,
                })

    df = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} power-grid rows to {out}")

    # Sanity print: a slice of the grid at fixed coverage_T0 = 2x, pivoted so
    # rows are Δp and columns are n_T0. Power should rise as you move DOWN
    # (bigger Δp) and to the RIGHT (more samples). If it doesn't, a sign or
    # variance term is off.
    print(df.query("coverage_T0 == 2.0").pivot_table(
        index="delta_p", columns="n_T0", values="power"
    ).round(2))


if __name__ == "__main__":
    main()
