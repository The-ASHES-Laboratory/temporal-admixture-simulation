"""
02_power_analysis.py
By Carter Clinton, Ph.D.
====================

Analytical statistical power to detect a true allele-frequency shift between
T0 (African source) and T1 (descendant cohort) across a grid of true effect
sizes, ancestral sample sizes, and ancestral sequencing coverages. Power is
computed under a two-sided normal test at per-locus significance `alpha`
(default 1e-3, a BH-FDR-style threshold for a ~500-locus curated panel), with
the null variance built from Wright-Fisher drift plus finite-sample and
coverage-dependent calling error at both time points.

The default T0/T1 interval is 16 generations (~400 years at 25 y/gen). The
true-effect grid runs from 0.01 to 0.40 in steps of 0.01.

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
    """Observation variance for n diploid individuals at given coverage.
    Unchanged from the original."""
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
    """Variance after `generations` of WF drift. Unchanged from the original."""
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
    """Two-sided analytical power to detect a true shift delta_true at level
    alpha. Unchanged from the original."""
    var_drift = drift_variance(p_mean, Ne, generations)
    var_T0_sample = sampling_variance(p_mean, n_T0, coverage_T0)
    var_T1_sample = sampling_variance(p_mean, n_T1, coverage_T1)
    var_obs_under_null = var_drift + var_T0_sample + var_T1_sample
    sd_obs = np.sqrt(var_obs_under_null)
    crit = norm.ppf(1.0 - alpha / 2.0) * sd_obs
    z_alt_pos = (delta_true - crit) / sd_obs
    z_alt_neg = (-delta_true - crit) / sd_obs
    power = norm.cdf(z_alt_pos) + norm.cdf(z_alt_neg)
    return float(np.clip(power, 0.0, 1.0))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--Ne", type=int, default=8000)
    parser.add_argument("--generations", type=int, default=16,
                        help="Generations post-admixture (T0 to T1 interval). Default 16.")
    parser.add_argument("--alpha", type=float, default=1e-3,
                        help="Per-test significance. Default 1e-3, a BH-FDR-"
                             "style threshold for a ~500-locus curated panel.")
    parser.add_argument("--p-mean", type=float, default=0.30,
                        help="Reference baseline frequency for variance calc")
    parser.add_argument("--n-T1", type=int, default=63)
    parser.add_argument("--coverage-T1", type=float, default=11.0)
    parser.add_argument("--out", type=str, default="data/power_grid.csv")
    args = parser.parse_args()

    deltas = np.round(np.arange(0.01, 0.41, 0.01), 2)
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
    print(f"Wrote {len(df)} power-grid rows to {out} (alpha={args.alpha}, "
          f"generations={args.generations})")
    print(df.query("coverage_T0 == 2.0").pivot_table(
        index="delta_p", columns="n_T0", values="power"
    ).round(2))

if __name__ == "__main__":
    main()
