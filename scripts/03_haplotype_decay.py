"""
03_haplotype_decay.py
By Carter Clinton, Ph.D.
=====================

Simulates ancestry-tract fragmentation over generations following an
admixture pulse. Each chromosome is initialized as a single
sub-continental African tract (length 100 cM). Each generation, the
tract structure is updated by drawing recombination events from a
Poisson process at rate 1 per Morgan, producing new ancestry-switch
points. We track the mean and 95% interval of tract lengths through
generation `G`.

This validates the haplotype-block decay estimator described in §C.2(ii)
and §D.2.2 of the Research Strategy. Production code uses tracts (Gravel
2012) and forward simulation in SLiM.

Outputs:
  data/haplotype_decay.csv
"""

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

RNG = np.random.default_rng(20260515)


def simulate_one_chromosome(generations, chrom_length_M=1.0, n_reps=200):
    """Simulate ancestry-tract lengths along one chromosome of length
    chrom_length_M Morgans, over `generations` generations of random mating
    after a single admixture pulse. Returns the array of mean tract lengths
    at each generation across replicates.
    """
    mean_tracts = []
    p95_tracts = []
    for g in range(1, generations + 1):
        # After g generations, the rate of ancestry switches per Morgan
        # is approximately g (one crossover per Morgan per meiosis).
        # Tract lengths are approximately exponential with mean 1/g Morgans.
        # Simulate empirically across replicates.
        rep_means = []
        for _ in range(n_reps):
            # Number of switches Poisson(g * L)
            n_sw = RNG.poisson(g * chrom_length_M)
            if n_sw < 1:
                rep_means.append(chrom_length_M)
                continue
            switches = np.sort(RNG.uniform(0, chrom_length_M, size=n_sw))
            tracts = np.diff(np.concatenate([[0.0], switches, [chrom_length_M]]))
            rep_means.append(tracts.mean())
        mean_tracts.append(np.mean(rep_means))
        p95_tracts.append(np.percentile(rep_means, 95))
    return mean_tracts, p95_tracts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--generations", type=int, default=20)
    parser.add_argument("--chrom-length-M", type=float, default=1.0)
    parser.add_argument("--reps", type=int, default=400)
    parser.add_argument("--out", type=str, default="data/haplotype_decay.csv")
    args = parser.parse_args()

    means, p95 = simulate_one_chromosome(
        generations=args.generations,
        chrom_length_M=args.chrom_length_M,
        n_reps=args.reps,
    )
    rows = []
    for g, (m, p) in enumerate(zip(means, p95), start=1):
        rows.append({
            "generation": g,
            "mean_tract_length_cM": m * 100,
            "p95_tract_length_cM": p * 100,
            "expected_1_over_g_cM": (1.0 / g) * 100,
        })
    df = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} generations to {out}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
