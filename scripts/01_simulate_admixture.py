"""
01_simulate_admixture.py
By Carter Clinton, Ph.D.
========================

Simulates allele-frequency change between an ancestral African source
population (T0) and a contemporary admixed descendant cohort (T1) sampled
`generations` after a single admixture pulse in the Americas (default: 16
generations, approximately 400 years at a 25-year generation time). The
simulation implements:

  - A Wright-Fisher allele-frequency trajectory for each focal locus under
    neutral drift in a population of effective size Ne, with a single pulse
    of admixture between an African source (frequency p_A) and a European
    source (frequency p_E).
  - Optional positive selection at a subset of loci (selection coefficient s).
  - Realistic sampling at T0 (African source) and T1 (descendant cohort) given
    finite sample size and per-individual sequencing coverage, which
    determines genotype-calling error.

Neutral and selected loci draw their source frequencies from one shared
Beta(prior_a, prior_b) prior (default 1.5, 1.5), so that the selection
coefficient is the only systematic difference between the two groups.

This is a pedagogical / preliminary-data simulation. Production analyses in
the proposed work use msprime for coalescent simulation under the inferred
demographic history and SLiM for forward-time cross-validation, as specified
in the Research Strategy.

Outputs:
  data/T0_T1_simulated_frequencies.csv
"""

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

RNG = np.random.default_rng(20260513)

def wf_trajectory(p0, Ne, generations, s=0.0):
    """Wright-Fisher trajectory with additive selection s. Unchanged."""
    p = p0
    for _ in range(generations):
        p_sel = p * (1.0 + s) / (1.0 + s * p)
        k = RNG.binomial(2 * Ne, p_sel)
        p = k / (2 * Ne)
        if p == 0.0 or p == 1.0:
            break
    return p

def simulate_locus(
    p_A,
    p_E,
    admixture_proportion_A,
    Ne,
    generations_post_admixture,
    s=0.0,
):
    """One locus. Unchanged. p_M0 is the descendant line's FOUNDING frequency
    (alpha*p_A + (1-alpha)*p_E); T0 itself is observed from p_A in main().
    """
    p_M0 = admixture_proportion_A * p_A + (1 - admixture_proportion_A) * p_E
    p_M_T1 = wf_trajectory(p_M0, Ne, generations_post_admixture, s=s)
    return p_M0, p_M_T1

def sample_frequency(p, n_individuals, coverage):
    """Observation model (finite sampling + coverage-dependent call error).
    Unchanged from the original.
    """
    n_haps = 2 * n_individuals
    if coverage >= 10:
        k = RNG.binomial(n_haps, p)
        return k / n_haps
    elif coverage >= 1:
        eps = 0.01 + 0.05 * (10 - coverage) / 9.0
        true_calls = RNG.binomial(n_haps, p)
        flipped_from_alt = RNG.binomial(true_calls, eps)
        flipped_from_ref = RNG.binomial(n_haps - true_calls, eps)
        called = true_calls - flipped_from_alt + flipped_from_ref
        return called / n_haps
    else:
        eps = 0.10
        true_calls = RNG.binomial(n_individuals, p)
        flipped_from_alt = RNG.binomial(true_calls, eps)
        flipped_from_ref = RNG.binomial(n_individuals - true_calls, eps)
        called = true_calls - flipped_from_alt + flipped_from_ref
        return called / n_individuals

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-loci-neutral", type=int, default=4000)
    parser.add_argument("--n-loci-selected", type=int, default=200)
    parser.add_argument("--Ne", type=int, default=8000)
    parser.add_argument("--generations", type=int, default=16,
                        help="Generations post-admixture (T0 to T1 interval). "
                             "Default 16 (~400 y at 25 y/gen).")
    parser.add_argument("--alpha", type=float, default=0.80,
                        help="African ancestry proportion at admixture")
    parser.add_argument("--prior-a", type=float, default=1.5,
                        help="Beta 'a' for the shared source-frequency prior "
                             "(both neutral and selected loci). Default 1.5.")
    parser.add_argument("--prior-b", type=float, default=1.5,
                        help="Beta 'b' for the shared source-frequency prior "
                             "(both neutral and selected loci). Default 1.5.")
    parser.add_argument("--n-T0", type=int, default=50)
    parser.add_argument("--n-T1", type=int, default=63)
    parser.add_argument("--coverage-T0", type=float, default=2.0)
    parser.add_argument("--coverage-T1", type=float, default=11.0)
    parser.add_argument("--out", type=str,
                        default="data/T0_T1_simulated_frequencies.csv")
    args = parser.parse_args()

    rows = []

    # ---------------- Neutral loci (s = 0) ----------------
    for i in range(args.n_loci_neutral):
        p_A = float(RNG.beta(args.prior_a, args.prior_b))
        p_E = float(RNG.beta(args.prior_a, args.prior_b))
        p0, p1 = simulate_locus(
            p_A=p_A, p_E=p_E,
            admixture_proportion_A=args.alpha,
            Ne=args.Ne,
            generations_post_admixture=args.generations,
            s=0.0,
        )
        obs_T0 = sample_frequency(p_A, args.n_T0, args.coverage_T0)
        obs_T1 = sample_frequency(p1, args.n_T1, args.coverage_T1)
        rows.append({
            "locus_id": f"neutral_{i:05d}",
            "category": "neutral",
            "p_A_true": p_A, "p_E_true": p_E,
            "p_M0_true": p0, "p_T1_true": p1,
            "p_T0_obs": obs_T0, "p_T1_obs": obs_T1,
            "delta_obs": obs_T1 - obs_T0,
            "selection_s": 0.0,
        })

    # ---------------- Selected loci (s > 0) ----------------
    for i in range(args.n_loci_selected):
        p_A = float(RNG.beta(args.prior_a, args.prior_b))
        p_E = float(RNG.beta(args.prior_a, args.prior_b))
        s = float(RNG.uniform(0.01, 0.05))
        p0, p1 = simulate_locus(
            p_A=p_A, p_E=p_E,
            admixture_proportion_A=args.alpha,
            Ne=args.Ne,
            generations_post_admixture=args.generations,
            s=s,
        )
        obs_T0 = sample_frequency(p_A, args.n_T0, args.coverage_T0)
        obs_T1 = sample_frequency(p1, args.n_T1, args.coverage_T1)
        rows.append({
            "locus_id": f"selected_{i:05d}",
            "category": "selected",
            "p_A_true": p_A, "p_E_true": p_E,
            "p_M0_true": p0, "p_T1_true": p1,
            "p_T0_obs": obs_T0, "p_T1_obs": obs_T1,
            "delta_obs": obs_T1 - obs_T0,
            "selection_s": s,
        })

    df = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} loci to {out}")
    print(df.groupby("category")[["delta_obs"]].describe())

if __name__ == "__main__":
    main()
