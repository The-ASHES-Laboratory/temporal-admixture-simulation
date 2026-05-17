"""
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
from scipy.stats import norm
from pathlib import Path

RNG = np.random.default_rng(20260514)


def sampling_variance(p, n, coverage):
    """Variance of observed allele frequency for n diploid individuals
    sequenced to per-site coverage `coverage`. Mixes binomial sampling
    variance with read-call error inflation at low coverage.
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
    """
    var_drift = drift_variance(p_mean, Ne, generations)
    var_T0_sample = sampling_variance(p_mean, n_T0, coverage_T0)
    var_T1_sample = sampling_variance(p_mean, n_T1, coverage_T1)
    var_obs_under_null = var_drift + var_T0_sample + var_T1_sample
    sd_obs = np.sqrt(var_obs_under_null)
    crit = norm.ppf(1.0 - alpha / 2.0) * sd_obs
    # Under alternative, observed delta ~ N(delta_true, var_obs - var_drift + var_drift_signal)
    # We use the same variance for null and alternative (small-shift assumption).
    z_alt_pos = (delta_true - crit) / sd_obs
    z_alt_neg = (-delta_true - crit) / sd_obs
    power = norm.cdf(z_alt_pos) + norm.cdf(z_alt_neg)
    return float(np.clip(power, 0.0, 1.0))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--Ne", type=int, default=8000)
    parser.add_argument("--generations", type=int, default=10,
                        help="Generations post-admixture (T0 to T1 interval)")
    parser.add_argument("--alpha", type=float, default=5e-5,
                        help="Per-test significance for power calc")
    parser.add_argument("--p-mean", type=float, default=0.30,
                        help="Reference baseline frequency for variance calc")
    parser.add_argument("--n-T1", type=int, default=63)
    parser.add_argument("--coverage-T1", type=float, default=11.0)
    parser.add_argument("--out", type=str, default="data/power_grid.csv")
    args = parser.parse_args()

    deltas = np.arange(0.02, 0.41, 0.02)
    n_T0_grid = [10, 20, 30, 40, 50, 75, 100]
    coverage_T0_grid = [0.5, 1.0, 2.0, 4.0, 8.0]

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
    print(df.query("coverage_T0 == 2.0").pivot_table(
        index="delta_p", columns="n_T0", values="power"
    ).round(2))


if __name__ == "__main__":
    main()
