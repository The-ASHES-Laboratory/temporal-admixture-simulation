"""
03_haplotype_decay_annotated.py
===============================

ANNOTATED TEACHING COPY of scripts/03_haplotype_decay.py.

Every executable line is IDENTICAL to the original; only comments and
docstrings have been added, so this file is a drop-in replacement.

--------------------------------------------------------------------------
WHAT THIS SCRIPT DOES
--------------------------------------------------------------------------
It answers the third design question: "How fast do ancestry tracts get
chopped up after admixture?" When two populations mix, each chromosome in
an early-generation descendant is a long mosaic of a few big ancestry
blocks (e.g. long African tracts, long European tracts). Every generation,
recombination cuts these blocks into shorter pieces. This script measures
how the MEAN tract length shrinks generation by generation, and checks it
against the textbook expectation. Output feeds Panel D.

--------------------------------------------------------------------------
THE POPULATION-GENETICS CONTENT
--------------------------------------------------------------------------
Genetic map distance is measured in Morgans (1 Morgan = expected 1 crossover
per meiosis; 1 cM = 0.01 Morgan). Key facts this simulation encodes:

  - Crossovers along a chromosome occur as a POISSON process at rate 1 per
    Morgan per meiosis.
  - After g generations of random mating post-admixture, ancestry-switch
    points have accumulated at rate ~ g per Morgan (roughly one meiosis of
    breakpoints per generation).
  - Therefore tract lengths are approximately EXPONENTIAL with mean 1/g
    Morgans. That "1/g" curve is the theoretical benchmark plotted alongside
    the simulation. Matching it validates the estimator.

This is the design rationale for pairing an ANCIENT cohort with a MODERN one:
tract lengths are a molecular clock for time-since-admixture, and having two
time points pins down the decay curve directly.
"""

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

# Seeded generator -> deterministic tract-length output on a given numpy.
RNG = np.random.default_rng(20260515)


def simulate_one_chromosome(generations, chrom_length_M=1.0, n_reps=200):
    """Simulate ancestry-tract lengths along one chromosome of length
    chrom_length_M Morgans, over `generations` generations of random mating
    after a single admixture pulse. Returns the array of mean tract lengths
    at each generation across replicates.

    ----------------------------------------------------------------------
    ALGORITHM (for each generation g, repeated n_reps times):
      1. Draw the number of ancestry switches on the chromosome as
         Poisson(g * L), where L is chromosome length in Morgans. The mean
         g*L follows directly from "rate g per Morgan over length L".
      2. Place those switch points uniformly at random along [0, L].
      3. The gaps between consecutive switches (including the two chromosome
         ends) ARE the tracts. Record their mean length for this replicate.
    Then average the per-replicate means to get the generation's mean tract
    length, and also record the 95th percentile across replicates as a band.
    ----------------------------------------------------------------------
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
            # (1) Number of switches ~ Poisson(g * L).
            n_sw = RNG.poisson(g * chrom_length_M)
            if n_sw < 1:
                # No switch this replicate: the whole chromosome is one tract
                # of full length. (Common only at g = 1 on a 1-Morgan chrom.)
                rep_means.append(chrom_length_M)
                continue

            # (2) Uniform switch positions along the chromosome, sorted.
            switches = np.sort(RNG.uniform(0, chrom_length_M, size=n_sw))

            # (3) Tracts = gaps between [start=0, switch_1, ..., switch_k, end=L].
            # np.diff on the padded, sorted array gives all segment lengths.
            tracts = np.diff(np.concatenate([[0.0], switches, [chrom_length_M]]))
            rep_means.append(tracts.mean())

        # Aggregate across replicates for this generation.
        mean_tracts.append(np.mean(rep_means))
        p95_tracts.append(np.percentile(rep_means, 95))
    return mean_tracts, p95_tracts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--generations", type=int, default=20)
    # (--chrom-length-M is in Morgans: 1.0 M = 100 cM.)
    parser.add_argument("--chrom-length-M", type=float, default=1.0)
    # (--reps: replicate chromosomes averaged per generation.)
    parser.add_argument("--reps", type=int, default=400)
    parser.add_argument("--out", type=str, default="data/haplotype_decay.csv")
    args = parser.parse_args()

    means, p95 = simulate_one_chromosome(
        generations=args.generations,
        chrom_length_M=args.chrom_length_M,
        n_reps=args.reps,
    )

    # Build one row per generation. Note the unit conversion: the simulation
    # works in Morgans; the CSV reports centiMorgans (x100) because cM is the
    # conventional unit for tract lengths in the literature and on Panel D.
    rows = []
    for g, (m, p) in enumerate(zip(means, p95), start=1):
        rows.append({
            "generation": g,
            "mean_tract_length_cM": m * 100,               # simulated mean
            "p95_tract_length_cM": p * 100,                # simulated 95th pct
            "expected_1_over_g_cM": (1.0 / g) * 100,       # theory benchmark
        })
    df = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} generations to {out}")

    # Sanity print: mean_tract_length_cM should track expected_1_over_g_cM
    # closely and both should DECREASE monotonically with generation. Close
    # agreement is the whole point -- it validates the simple estimator against
    # the 1/g theory before you trust it on real data.
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
