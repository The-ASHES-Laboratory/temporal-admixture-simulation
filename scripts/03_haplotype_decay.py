"""
03_haplotype_decay.py
By Carter Clinton, Ph.D.
=====================

Simulates the decay of continuous ancestry-tract length with time since a
single admixture pulse. Crossovers accumulate along a chromosome at rate g
per Morgan after g generations; each resulting segment is assigned an ancestry
(African with probability alpha, otherwise European), adjacent same-ancestry
segments are merged into ancestry tracts, and African and European tracts are
measured separately. This yields the standard hybrid-isolation expectations:

  mean African  tract = 1 / ((1 - alpha) * g)  Morgans
  mean European tract = 1 / (alpha       * g)  Morgans

Tracts are pooled across replicate chromosomes; the reported band is the
5th-95th percentile of the tract-length distribution per ancestry. On a finite
chromosome the simulated means fall below theory at low g (most strongly for
the longer African tracts); raise --chrom-length-M to reduce this.

Outputs:
  data/haplotype_decay.csv
"""

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

RNG = np.random.default_rng(20260515)

def simulate_tracts_one_generation(g, alpha, chrom_length_M, n_reps):
    """Simulate ancestry tracts on a chromosome of length chrom_length_M
    Morgans, g generations after a single admixture pulse, pooling tracts
    across n_reps replicate chromosomes.

    Returns (afr_lengths_M, eur_lengths_M): two 1-D numpy arrays of tract
    lengths in Morgans, pooled across all replicates.
    """
    afr, eur = [], []
    for _ in range(n_reps):
        # (1) Recombination breakpoints along the chromosome: Poisson(g*L).
        n_sw = RNG.poisson(g * chrom_length_M)
        if n_sw < 1:
            # No crossover: one segment spanning the whole chromosome. Its
            # ancestry is African w.p. alpha, else European.
            if RNG.random() < alpha:
                afr.append(chrom_length_M)
            else:
                eur.append(chrom_length_M)
            continue

        # (2) Segment boundaries from sorted uniform breakpoints.
        switches = np.sort(RNG.uniform(0, chrom_length_M, size=n_sw))
        bounds = np.concatenate([[0.0], switches, [chrom_length_M]])
        seg_lengths = np.diff(bounds)                      # recombination segments
        n_seg = seg_lengths.size

        # (3) Assign each segment an ancestry (1 = African w.p. alpha).
        anc = (RNG.random(n_seg) < alpha).astype(int)

        # (4) Merge adjacent same-ancestry segments -> ancestry tracts.
        #     A new tract starts wherever ancestry changes; sum segment
        #     lengths within each run of identical ancestry.
        change = np.concatenate([[True], anc[1:] != anc[:-1]])
        tract_start_idx = np.flatnonzero(change)
        tract_anc = anc[tract_start_idx]
        # Sum seg_lengths within each run using reduceat on the run starts.
        tract_len = np.add.reduceat(seg_lengths, tract_start_idx)

        afr.extend(tract_len[tract_anc == 1].tolist())
        eur.extend(tract_len[tract_anc == 0].tolist())

    return np.asarray(afr, dtype=float), np.asarray(eur, dtype=float)

def summarize(lengths_M):
    """Mean and 5th/95th percentiles of a pooled tract-length array,
    returned in cM. Empty-safe (returns NaNs)."""
    if lengths_M.size == 0:
        return np.nan, np.nan, np.nan
    cM = lengths_M * 100.0
    return float(cM.mean()), float(np.percentile(cM, 5)), float(np.percentile(cM, 95))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--generations", type=int, default=20)
    parser.add_argument("--alpha", type=float, default=0.80,
                        help="African ancestry proportion. Sets the ancestry-switch "
                             "rate 2*alpha*(1-alpha)*g.")
    parser.add_argument("--chrom-length-M", type=float, default=1.0)
    parser.add_argument("--reps", type=int, default=400)
    parser.add_argument("--out", type=str, default="data/haplotype_decay.csv")
    args = parser.parse_args()

    a = args.alpha
    rows = []
    for g in range(1, args.generations + 1):
        afr_M, eur_M = simulate_tracts_one_generation(
            g=g, alpha=a, chrom_length_M=args.chrom_length_M, n_reps=args.reps)
        afr_mean, afr_p05, afr_p95 = summarize(afr_M)
        eur_mean, eur_p05, eur_p95 = summarize(eur_M)
        rows.append({
            "generation": g,
            # African (major) tracts: theory mean 1/((1-a)*g) Morgans -> cM.
            "afr_mean_cM": afr_mean,
            "afr_p05_cM": afr_p05,
            "afr_p95_cM": afr_p95,
            "afr_expected_cM": (1.0 / ((1.0 - a) * g)) * 100.0,
            # European (minor) tracts: theory mean 1/(a*g) Morgans -> cM.
            "eur_mean_cM": eur_mean,
            "eur_p05_cM": eur_p05,
            "eur_p95_cM": eur_p95,
            "eur_expected_cM": (1.0 / (a * g)) * 100.0,
        })

    df = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} generations to {out} (alpha={a})")
    # Sanity: afr_mean_cM should track afr_expected_cM from g~5 on (truncated
    # below it at low g on a 1-Morgan chromosome); eur_mean_cM should track
    # eur_expected_cM throughout. Both decrease monotonically.
    print(df[["generation", "afr_mean_cM", "afr_expected_cM",
              "eur_mean_cM", "eur_expected_cM"]].round(2).to_string(index=False))

if __name__ == "__main__":
    main()
