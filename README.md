# temporal-admixture-simulation

A small, reproducible simulation toolkit for studying temporally paired (T₀/T₁) study designs in admixed human populations.

The toolkit answers three questions that arise whenever a researcher is considering pairing an ancient (T₀) cohort with a contemporary descendant (T₁) cohort:

1. How much statistical power does the design have to detect a true allele-frequency shift between T₀ and T₁, as a function of sample sizes and sequencing coverage?
2. How separable are neutral drift and positive selection in the observed Δp distribution at realistic effect sizes?
3. How quickly do ancestry tracts decay across generations under recombination, and where does the design place me on that curve?

The tools are deliberately simple. The core is roughly 600 lines of `numpy` Wright-Fisher and Poisson-recombination code. There is no compiled C dependency, no msprime requirement, and no hidden state. Everything is seeded and reproducible.

---

## What's inside

```
temporal-admixture-simulation/
  scripts/
    01_simulate_admixture.py        # Wright-Fisher allele-frequency simulation
    02_power_analysis.py            # analytical power grid (FST-style)
    03_haplotype_decay.py           # ancestry-tract decay via Poisson recombination
    04_generate_figure.py           # four-panel summary figure
    06_build_variant_panel.py       # optional: build a curated variant panel CSV
  data/                             # CSV outputs from the scripts
  figures/                          # PNG + PDF figure outputs
  teaching/                         # annotated learning copies + companion guide
```

The `scripts/` here are the maintained research pipeline. For a fully
**annotated**, line-by-line teaching version with a companion guide, see
[`teaching/`](teaching/) — start with `teaching/annotated/COMPANION_GUIDE.md`.
The annotated copies reproduce the original first-release behavior for
learning; `scripts/` additionally carries two modeling fixes and four
consistency items (documented in the guide's §7/§7a).

---

## Quick start

Requirements: Python 3.10+, numpy, pandas, scipy, matplotlib.

```bash
git clone https://github.com/The-ASHES-Laboratory/temporal-admixture-simulation.git
cd temporal-admixture-simulation
pip install -r requirements.txt

python3 scripts/01_simulate_admixture.py
python3 scripts/02_power_analysis.py --alpha 1e-3
python3 scripts/03_haplotype_decay.py
python3 scripts/04_generate_figure.py
```

All scripts are seeded. Re-running from a clean checkout reproduces the figure byte-for-byte on the same numpy version.

---

## What each script does

### `01_simulate_admixture.py` — allele-frequency simulation

Simulates an admixture pulse between two source populations (default: AFR + EUR proportions α and 1−α) followed by `--generations` of Wright-Fisher drift in a population of effective size `--Ne`, with optional additive selection at a configurable subset of loci. The script samples both the ancient (T₀) and modern (T₁) cohorts with realistic genotype-calling error as a function of per-individual coverage.

Outputs `data/T0_T1_simulated_frequencies.csv` (one row per simulated locus).

Useful flags:
```
--n-loci-neutral 4000        # number of neutral loci
--n-loci-selected 200        # number of loci under selection
--generations 10             # T0->T1 interval in generations
--Ne 8000                    # effective population size
--alpha 0.80                 # ancestry proportion of source A
--n-T0 50                    # ancient sample size
--n-T1 63                    # modern sample size
--coverage-T0 2.0            # ancient mean per-site coverage
--coverage-T1 11.0           # modern mean per-site coverage
```

### `02_power_analysis.py` — analytical power grid

Computes statistical power to detect a true allele-frequency shift Δp between T₀ and T₁ across a grid of (T₀ sample size, T₀ coverage, Δp), at a user-specified significance threshold. The test combines Wright-Fisher drift variance, T₀ and T₁ sampling variance, and a low-coverage genotype-error term.

Outputs `data/power_grid.csv` (one row per grid combination).

Useful flags:
```
--alpha 1e-3                 # per-test significance (FDR-style for ~500 loci)
--generations 10
--Ne 8000
--p-mean 0.30                # reference allele frequency for variance
--n-T1 63 --coverage-T1 11
```

### `03_haplotype_decay.py` — ancestry-tract decay

Simulates how ancestry tracts fragment under random recombination across post-admixture generations. Each generation, the chromosome is broken at a Poisson rate of one crossover per Morgan, and tract lengths are tracked across replicate chromosomes.

Outputs `data/haplotype_decay.csv`. Empirical mean tract length closely tracks the theoretical 1/g Morgan expectation across generations.

Useful flags:
```
--generations 20             # number of generations to track
--chrom-length-M 1.0         # chromosome length in Morgans
--reps 400                   # replicate chromosomes
```

### `04_generate_figure.py` — four-panel summary

Reads the three CSVs and produces a four-panel figure:

- Panel A: T₀ / T₁ study-design schematic
- Panel B: Power curves as a function of T₀ sample size, parameterized by Δp
- Panel C: Distribution of observed Δp under neutral drift versus positive selection
- Panel D: Ancestry-tract length decay across generations, simulated mean against the 1/g expectation

Outputs `figures/preliminary_data_figure.png` (300 dpi) and `.pdf` (vector).

### `06_build_variant_panel.py` — optional variant-panel scaffold

Builds a CSV scaffold for a curated variant panel covering GWAS Catalog hits, ClinVar pathogenic / likely-pathogenic variants, and PharmGKB Tier-1 variants.

The committed 138-variant seed panel lives at [`data/curated_variant_panel.csv`](data/curated_variant_panel.csv); the full table is rendered inline in [`data/README.md`](data/README.md).

---

## Customizing for your design

Every script takes its parameters from the command line, so the workflow is the same regardless of the population pair you are studying:

```bash
# Example: 12-generation T0/T1 design with 30 ancient samples at 1x coverage
python3 scripts/01_simulate_admixture.py --generations 12 --n-T0 30 --coverage-T0 1.0
python3 scripts/02_power_analysis.py --generations 12 --n-T0 30 --coverage-T0 1.0 --alpha 1e-3
python3 scripts/03_haplotype_decay.py --generations 12
python3 scripts/04_generate_figure.py
```

For sensitivity analysis, sweep `--generations` or `--alpha` across a range and re-render the figure.

---

## Limitations and where production tooling belongs

This toolkit is a transparent reference implementation, not a production population-genetics package. For real inference on real data:

- Replace the Wright-Fisher trajectory in `01_simulate_admixture.py` with an `msprime` coalescent simulation under a jointly inferred demographic model (e.g., from `momi2` or `dadi`).
- Replace the analytical power calculation with empirical permutation testing on the actual T₀ / T₁ allele-frequency data.
- Replace the Poisson-recombination ancestry-tract simulation with `tracts` (Gravel 2012) or with `SLiM` forward-time simulation under the inferred demographic history.

The numpy reference here is intended for teaching, design-stage exploration, and methods proof-of-concept. Production analyses should use the canonical tools.

---

## Citation

If you use this toolkit, please cite:

> Carter K. Clinton (2026). temporal-admixture-simulation: a reproducible Wright-Fisher toolkit for temporally paired admixture-genomic design. https://github.com/The-ASHES-Laboratory/temporal-admixture-simulation

See `CITATION.cff` for machine-readable citation metadata.

---

## License

MIT. See `LICENSE`.
