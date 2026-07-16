"""
01_simulate_admixture_annotated.py
==================================

ANNOTATED TEACHING COPY of scripts/01_simulate_admixture.py.

Every executable line is IDENTICAL to the original, so this file is a
drop-in replacement and reproduces the same output byte-for-byte on the
same numpy version. Only comments and docstrings have been added.

--------------------------------------------------------------------------
WHAT THIS SCRIPT DOES (the 30-second version)
--------------------------------------------------------------------------
It builds a synthetic dataset that mimics what we would observe if we
genotyped an ancient cohort (T0) and its modern descendant cohort (T1) at
a panel of loci. For each locus it:

  1. Creates an admixed starting frequency by mixing an African source
     allele frequency (p_A) and a European source allele frequency (p_E)
     in proportion alpha : (1 - alpha).                        [the pulse]
  2. Evolves that frequency forward for `generations` under Wright-Fisher
     drift, optionally with additive selection.                [the drift]
  3. "Sequences" both cohorts: turns the TRUE frequencies into NOISY
     OBSERVED frequencies, where the noise depends on sample size and
     per-individual coverage.                            [the observation]

The output CSV (one row per locus) is what panels C of the summary figure
and all downstream drift-vs-selection comparisons are built from.

--------------------------------------------------------------------------
THE MENTAL MODEL: three layers, kept deliberately separate
--------------------------------------------------------------------------
    TRUTH            ->   EVOLUTION          ->   OBSERVATION
    p_A, p_E, alpha       Wright-Fisher drift      finite sampling +
    (source freqs)        (+ optional selection)   sequencing error

Keeping these three layers as separate functions is the whole pedagogical
point: `simulate_locus` owns truth+evolution, `sample_frequency` owns
observation, and you can swap either one out without touching the other.
--------------------------------------------------------------------------

Original header follows:

01_simulate_admixture.py
By Carter Clinton, Ph.D.
========================

Simulates allele-frequency change between an ancestral source population (T0)
and a contemporary admixed descendant cohort (T1) sampled `generations` after
the admixture pulse (default: 10 generations, approximately 250 years at a
25-year generation time). The simulation implements:

  - A Wright-Fisher allele-frequency trajectory for each focal locus under
    neutral drift in a population of effective size Ne, with a single pulse
    of admixture between an African source (frequency p_A) and a European
    source (frequency p_E) at generation T_adm.
  - Optional positive selection at a subset of loci (selection coefficient s).
  - Realistic sampling at T0 (ancestral pool) and T1 (descendant cohort)
    given finite sample size and per-individual sequencing coverage, which
    determines genotype-calling error.

This is a pedagogical / preliminary-data simulation. Production analyses
in the proposed work use msprime for coalescent simulation under the
inferred demographic history and SLiM for forward-time cross-validation,
as specified in §C.2 and §D.2 of the Research Strategy.

Outputs:
  data/T0_T1_simulated_frequencies.csv

Author: Carter D. Clinton, ASHES Laboratory, NC State University
"""

import argparse
import numpy as np
import pandas as pd
from pathlib import Path

# --------------------------------------------------------------------------
# REPRODUCIBILITY: one seeded generator for the whole module.
# --------------------------------------------------------------------------
# `default_rng(seed)` builds a modern numpy random generator (PCG64) seeded
# with a fixed integer. Because it is created ONCE here at import time and
# every function below draws from this same RNG, the entire run is
# deterministic: same numpy version + same code path => identical CSV.
#
# Consequence to be aware of when you edit: the sequence of random draws is
# shared state. If you add, remove, or reorder any RNG.<draw>() call above
# an existing one, every downstream number shifts. That is expected and
# fine, but it means "why did my neutral loci change when I only touched the
# selected-loci loop?" usually has this answer. To make a block reproducible
# in isolation, give it its own generator (e.g. rng = np.random.default_rng(k)).
RNG = np.random.default_rng(20260513)


def wf_trajectory(p0, Ne, generations, s=0.0):
    """Wright-Fisher trajectory with selection coefficient s (additive).

    Returns the final allele frequency after `generations` of drift + selection.

    ----------------------------------------------------------------------
    THE POPULATION-GENETICS CONTENT
    ----------------------------------------------------------------------
    This is the classic Wright-Fisher model, the workhorse null model of
    a finite randomly-mating population:

      - The population has effective size Ne, so 2*Ne allele copies
        (diploid => two copies per individual).
      - Each generation is formed by drawing 2*Ne new copies at random,
        with replacement, from the current allele pool. That random draw
        IS genetic drift: with a finite pool, the frequency wobbles even
        with no selection, and the wobble is larger when Ne is smaller.

    Selection is layered on FIRST, then drift samples the post-selection
    pool. The deterministic selection step nudges the frequency toward the
    favored allele; drift then adds sampling noise on top.
    """
    p = p0
    for _ in range(generations):
        # --- Selection step (deterministic) ---------------------------------
        # Additive selection on the allele: the favored allele's relative
        # contribution is up-weighted by (1 + s), and we renormalize so the
        # result is still a valid frequency in [0, 1]. With s = 0 this line
        # is an identity (p_sel == p), i.e. pure neutral drift.
        #
        # Note this is a haploid-style / allele-level additive form:
        #   p_sel = p(1+s) / (1 + s*p)
        # It is the intended simple teaching form, not the full diploid
        # genotype-fitness recursion (see companion guide, "Selection model").
        p_sel = p * (1.0 + s) / (1.0 + s * p)

        # --- Drift step (stochastic) ----------------------------------------
        # Draw the number of favored-allele copies among 2*Ne gametes as a
        # Binomial(2*Ne, p_sel). Dividing by 2*Ne gives next generation's
        # frequency. This binomial resampling is exactly Wright-Fisher drift.
        k = RNG.binomial(2 * Ne, p_sel)
        p = k / (2 * Ne)

        # --- Absorbing boundaries -------------------------------------------
        # Once an allele is lost (p == 0) or fixed (p == 1) it can never
        # return under drift alone, so we stop early. This is both correct
        # and a small speed-up.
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
    """One locus: pre-admixture African allele freq p_A, admixture event
    creating an admixed population with starting freq
    p_M = alpha * p_A + (1 - alpha) * p_E, then `generations_post_admixture`
    generations of drift (and optional selection).

    ----------------------------------------------------------------------
    Returns a 2-tuple (p_M0, p_M_T1):
      p_M0   = the FOUNDING frequency of the admixed descendant line at the
               moment of the pulse (t = 0). NOTE: this is NOT the T0 cohort.
               In this design T0 is the African SOURCE (p_A) -- the enslaved
               Africans trafficked from the continent, treated as unadmixed;
               admixture happens once in the Americas via mixing with the
               European enslaver source (p_E). p_M0 is the descendant line's
               starting point, stored for reference; the observed T0 in main()
               is drawn from p_A, which is correct for this demographic model.
      p_M_T1 = the TRUE frequency after `generations` of evolution (t = T1).
    Both are TRUE (noise-free) frequencies; sampling noise is added later.
    ----------------------------------------------------------------------
    """
    # The admixture pulse: a single mixing event. The admixed population's
    # starting frequency is the ancestry-weighted average of the two sources.
    # alpha is the African contribution; (1 - alpha) is the European one.
    p_M0 = admixture_proportion_A * p_A + (1 - admixture_proportion_A) * p_E

    # Evolve that starting frequency forward to T1 under drift (+selection).
    p_M_T1 = wf_trajectory(p_M0, Ne, generations_post_admixture, s=s)
    return p_M0, p_M_T1


def sample_frequency(p, n_individuals, coverage):
    """Estimate allele frequency from a finite sample of n individuals at
    given mean per-site coverage. For coverage >= 10x, modeled as
    binomial draw of 2n haplotypes; for low coverage, modeled with a
    pseudo-haploid single-read draw plus a small genotype-calling error.

    ----------------------------------------------------------------------
    THE OBSERVATION MODEL (this is where aDNA realism lives)
    ----------------------------------------------------------------------
    Given a TRUE frequency p, what would we actually MEASURE from n
    individuals sequenced to a given depth? Two things degrade the estimate:

      (1) Finite sample size -> binomial sampling noise (fewer individuals =
          noisier estimate). Always present.
      (2) Low coverage -> we may miscall genotypes. Modeled here as a
          per-read error probability `eps` that flips reference<->alternate.

    Three coverage regimes, from best to worst:
      >= 10x : high confidence diploid calls. Only sampling noise; each of
               the 2n haplotypes is observed correctly.
      1-10x  : diploid genotype-likelihood calling with error `eps` that
               grows as coverage drops (1% at 10x up to ~6% at 1x).
      < 1x   : pseudo-haploid. Too shallow to call a diploid genotype, so we
               take ONE random read per individual (n draws, not 2n) and
               assign a flat 10% error. This is the standard aDNA strategy
               for very low coverage ancient samples.
    """
    n_haps = 2 * n_individuals  # diploid: two haplotypes per individual

    if coverage >= 10:
        # High coverage: clean diploid calls. Draw the count of alt alleles
        # among all 2n haplotypes as Binomial(2n, p); that IS the estimate.
        k = RNG.binomial(n_haps, p)
        return k / n_haps

    elif coverage >= 1:
        # Moderate coverage. Error rate interpolates linearly from 1% at 10x
        # to ~6% at 1x:  eps = 0.01 + 0.05*(10 - coverage)/9.
        eps = 0.01 + 0.05 * (10 - coverage) / 9.0

        # Start from the true count of alt-carrying haplotypes ...
        true_calls = RNG.binomial(n_haps, p)
        # ... then let sequencing error flip calls both directions:
        #   some true-alt reads get miscalled as ref (lose them), and
        #   some true-ref reads get miscalled as alt (gain them).
        flipped_from_alt = RNG.binomial(true_calls, eps)
        flipped_from_ref = RNG.binomial(n_haps - true_calls, eps)
        called = true_calls - flipped_from_alt + flipped_from_ref
        return called / n_haps

    else:
        # Pseudo-haploid: one random read per individual, no genotype call.
        # Denominator is n (one read/individual), NOT 2n. Flat 10% error.
        eps = 0.10
        true_calls = RNG.binomial(n_individuals, p)
        flipped_from_alt = RNG.binomial(true_calls, eps)
        flipped_from_ref = RNG.binomial(n_individuals - true_calls, eps)
        called = true_calls - flipped_from_alt + flipped_from_ref
        return called / n_individuals


def main():
    # ----------------------------------------------------------------------
    # COMMAND-LINE INTERFACE
    # ----------------------------------------------------------------------
    # Every knob is exposed as a flag with a default. To customize for a new
    # design you never edit the code -- you pass flags. See the companion
    # guide for a table of every flag and how to sweep them.
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-loci-neutral", type=int, default=4000)
    parser.add_argument("--n-loci-selected", type=int, default=200)
    parser.add_argument("--Ne", type=int, default=8000)
    parser.add_argument("--generations", type=int, default=10,
                        help="Generations post-admixture (T0 to T1 interval)")
    # NOTE (consistency): the code default here is 10. docs/parameters.md
    # states 16 (mid-18th-century pulse at 25 y/gen). They disagree; pick one
    # explicitly with --generations for any run you intend to report. See the
    # companion guide, "Known inconsistencies", item 1.
    parser.add_argument("--alpha", type=float, default=0.80,
                        help="African ancestry proportion at admixture")
    parser.add_argument("--n-T0", type=int, default=50)
    parser.add_argument("--n-T1", type=int, default=63)
    parser.add_argument("--coverage-T0", type=float, default=2.0)
    parser.add_argument("--coverage-T1", type=float, default=11.0)
    parser.add_argument("--out", type=str,
                        default="data/T0_T1_simulated_frequencies.csv")
    args = parser.parse_args()

    rows = []

    # ----------------------------------------------------------------------
    # NEUTRAL LOCI (s = 0): the null background.
    # ----------------------------------------------------------------------
    for i in range(args.n_loci_neutral):
        # Source allele frequencies are drawn from a Beta(0.5, 0.5)
        # distribution. Beta(0.5, 0.5) is U-shaped: it piles mass near 0 and
        # near 1, which mimics a realistic site-frequency spectrum where most
        # variants are common-in-one-population / rare-in-the-other -- a
        # "broad MAF spectrum" as the original comment notes.
        p_A = float(RNG.beta(0.5, 0.5))  # broad MAF spectrum
        p_E = float(RNG.beta(0.5, 0.5))

        # Truth + evolution for this locus, with NO selection.
        p0, p1 = simulate_locus(
            p_A=p_A, p_E=p_E,
            admixture_proportion_A=args.alpha,
            Ne=args.Ne,
            generations_post_admixture=args.generations,
            s=0.0,
        )

        # Observation layer. NOTE the asymmetry that mirrors the real design:
        #  - T0 is observed as the ANCESTRAL SOURCE pool (p_A) at low coverage.
        #  - T1 is observed as the EVOLVED admixed pool (p1) at high coverage.
        obs_T0 = sample_frequency(p_A, args.n_T0, args.coverage_T0)
        obs_T1 = sample_frequency(p1, args.n_T1, args.coverage_T1)

        rows.append({
            "locus_id": f"neutral_{i:05d}",
            "category": "neutral",
            "p_A_true": p_A, "p_E_true": p_E,        # source truths
            "p_M0_true": p0, "p_T1_true": p1,        # admixed truths (t0, t1)
            "p_T0_obs": obs_T0, "p_T1_obs": obs_T1,  # what we "measure"
            "delta_obs": obs_T1 - obs_T0,            # the key readout: Δp
            "selection_s": 0.0,
        })

    # ----------------------------------------------------------------------
    # SELECTED LOCI (s > 0): the signal we hope to detect above the null.
    # ----------------------------------------------------------------------
    for i in range(args.n_loci_selected):
        # Beta(1.5, 1.5) is bell-shaped (mass toward the middle), so selected
        # loci start at intermediate frequencies where selection has the most
        # room to move them -- an allele already near 0 or 1 can't shift much.
        p_A = float(RNG.beta(1.5, 1.5))
        p_E = float(RNG.beta(1.5, 1.5))

        # Each selected locus gets its own selection coefficient drawn
        # uniformly from [0.01, 0.05] -- weak-to-moderate positive selection.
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

    # ----------------------------------------------------------------------
    # WRITE OUTPUT + a quick sanity summary.
    # ----------------------------------------------------------------------
    df = pd.DataFrame(rows)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)  # create data/ if missing
    df.to_csv(out, index=False)
    print(f"Wrote {len(df)} loci to {out}")

    # The describe() below is your first sanity check: the mean delta_obs for
    # neutral loci should sit near 0 (drift is symmetric), while selected loci
    # should show a positive mean shift. If neutral isn't ~0, something in the
    # observation or drift layer is biased.
    print(df.groupby("category")[["delta_obs"]].describe())


if __name__ == "__main__":
    main()
