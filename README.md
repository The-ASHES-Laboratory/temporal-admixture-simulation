# Preliminary Simulation Package

**MIRA R35 application: A Temporal Genomic Framework for Characterizing Ancestry-Stratified Allelic Variation and Disease-Relevant Loci in Admixed Populations**

PI: Carter D. Clinton, Ph.D. (ASHES Laboratory, NC State University)
Last updated: 13 May 2026

---

## Purpose

This package provides reproducible, self-contained simulations that validate the analytical foundations of the proposed Hillsborough Legacy Project (HLP) temporally paired ($T_0/T_1$) admixture-genomic design. It substitutes simulation-based preliminary results in the four areas where the application would otherwise depend on data not yet in hand (Hillsborough soil aDNA, descendant whole-genome sequencing).

The package establishes that:

1. The $T_0/T_1$ design is well-powered to detect biologically meaningful allele-frequency shifts at curated disease-relevant loci under realistic sample-size, coverage, and demographic assumptions.
2. The distribution of observed allele-frequency change under positive selection is separable from the distribution expected under neutral drift, supporting the drift-vs-selection test described in §C.2(i) and §D.2.1 of the Research Strategy.
3. Ancestry-tract decay across 16 generations follows the theoretical $1/g$ Morgan expectation, with empirical variance consistent with the haplotype-block decay estimator described in §C.2(ii) and §D.2.2.
4. The simulation framework is transparent, reproducible, and contained in fewer than 600 lines of code.

These results are **simulation-derived** and serve as methodological proof-of-concept. They do not substitute for the empirical $T_0/T_1$ data that the proposed work will generate. Production analyses in the awarded period will use **msprime** for coalescent simulation under the inferred demographic history and **SLiM** for forward-time cross-validation, as specified in the Research Strategy.

---

## NIH and NIGMS Mission Alignment

This work generates foundational knowledge about how admixture, recombination, drift, and selection jointly shape the genetic architecture of complex traits in admixed populations, the kind of fundamental population-genetic question that falls squarely within the NIGMS mission. The simulation package does not propose a clinical trial, does not propose disease-specific research, and does not propose changes to standard of care. It establishes the analytical capacity to characterize evolutionary dynamics of disease-relevant variation, which is the basic-science capacity that NIGMS-funded programs are designed to build.

---

## Repository layout

```
temporal-admixture-simulation/
  README.md                              <- this file
  LICENSE
  .gitignore
  scripts/
    01_simulate_admixture.py             <- Wright-Fisher T0/T1 simulation
    02_power_analysis.py                 <- analytical power grid
    03_haplotype_decay.py                <- ancestry-tract decay simulation
    04_generate_figure.py                <- four-panel preliminary figure
```

Running the pipeline below generates the intermediate CSVs (`T0_T1_simulated_frequencies.csv`, `power_grid.csv`, `haplotype_decay.csv`) and the final four-panel figure (`preliminary_data_figure.png`, `.pdf`) locally; these outputs are not tracked in the repository.

---

## Reproducing the figure

Requirements: Python 3.10+, numpy, pandas, scipy, matplotlib.

```bash
git clone https://github.com/The-ASHES-Laboratory/temporal-admixture-simulation.git
cd temporal-admixture-simulation
python3 scripts/01_simulate_admixture.py
python3 scripts/02_power_analysis.py --alpha 1e-3
python3 scripts/03_haplotype_decay.py
python3 scripts/04_generate_figure.py
```

All scripts are seeded; outputs are deterministic.

---

## Simulation parameters and rationale

| Parameter | Value | Source / rationale |
|---|---|---|
| Effective population size $N_e$ | 8,000 | Standard prior for African-descended founder populations in the Americas (Gravel et al. 2011; Tishkoff et al. 2009). |
| Generations post-admixture | 16 | Mid-18th-century admixture pulse to present, generation time 25 y. |
| African ancestry proportion $\alpha$ | 0.80 | Reflects the elevated African ancestry expected for a rural Piedmont lineage with limited 20th-century out-migration; sensitivity to $\alpha \in [0.65, 0.90]$ is preserved by drift dominance for sub-pulse contributions. |
| $T_0$ sample size | 10-100 (grid) | Brackets the plausible yield of usable endogenous-coverage burials at the Hillsborough site, anchored to NYABG yield rates (Clinton & Jackson 2025). |
| $T_0$ coverage | 0.5-8x (grid) | Bracketing range typical of burial-soil aDNA recovery. |
| $T_1$ sample size | 63 | Enrolled descendant cohort. |
| $T_1$ coverage | 11x | NovaSeq X Plus, 3 lanes, target mean autosomal coverage. |
| Selection coefficient $s$ (selected loci) | Uniform[0.01, 0.05] | Realistic positive-selection range for human cardiometabolic and immune variants in recent timescales. |
| Significance threshold $\alpha$ | $10^{-3}$ | FDR-adjusted per-test threshold for ~500 curated GWAS Catalog + ClinVar P/LP + PharmGKB Tier-1 loci at $q < 0.05$. |

---

## Key results (see figure)

**Panel A.** Study design schematic. Single admixture pulse approximately 16 generations before the present; $T_0$ from burial-soil aDNA, $T_1$ from saliva-derived whole-genome sequencing of enrolled descendants.

**Panel B.** Power as a function of $T_0$ sample size at fixed $T_0$ coverage = 2x, $T_1 = 63$ at 11x. At $\alpha = 10^{-3}$ (FDR-adjusted for ~500 curated loci):
- For true $\Delta p = 0.20$: 38% power at $n_{T_0} = 50$; 60% at $n_{T_0} = 100$.
- For true $\Delta p = 0.25$: 66% power at $n_{T_0} = 50$; 91% at $n_{T_0} = 100$.
- For true $\Delta p = 0.30$: 88% power at $n_{T_0} = 50$; 98% at $n_{T_0} = 100$.

The program is well-powered for moderate-to-large frequency shifts of the magnitude characteristic of admixture-driven and post-admixture-selection signals at disease-relevant loci.

**Panel C.** The simulated distribution of observed $\Delta p = \hat{p}_{T_1} - \hat{p}_{T_0}$ under neutral drift (n = 4,000 loci) is sharply concentrated near zero (sd ≈ 0.094), while the corresponding distribution under positive selection ($s \in [0.01, 0.05]$, n = 200) is shifted to positive values (mean $\Delta p \approx 0.10$). The two distributions are statistically separable, supporting the drift-vs-selection classification framework in §D.2.1.

**Panel D.** Mean ancestry-tract length decays from 100 cM at admixture to approximately 6 cM after 16 generations and approximately 5 cM after 20 generations, closely tracking the theoretical $1/g$ Morgan expectation, with empirical 95th-percentile bands consistent with Poisson recombination dynamics. This validates the haplotype-block decay estimator that will be applied at disease-relevant loci in Aim 2 of the proposed work.

---

## What this preliminary work does and does not establish

**This package establishes:**
- The analytical framework is mathematically sound and produces the expected statistical signatures under a realistic demographic model.
- Statistical power for the proposed sample sizes is sufficient to detect biologically meaningful allele-frequency shifts at curated disease-relevant loci.
- The drift-vs-selection test has separable null and alternative distributions under realistic effect sizes.
- The haplotype-block decay estimator recovers the theoretical expectation, providing a reference against which the empirical $T_0/T_1$ data can be benchmarked.

**This package does not establish:**
- Empirical yield of endogenous-human DNA from Hillsborough burial soils. This will be determined when soil aDNA processing begins following installation and qualification of the ASHES Laboratory aDNA platform (delivered May 2026; first extractions expected by mid-June 2026; first sequencing results expected by late August 2026).
- Empirical descendant whole-genome data. Saliva collection is complete for all 63 enrolled participants; libraries have been prepared and are queued for sequencing at Admera Health on NovaSeq X Plus.
- Validation against the actual Hillsborough demographic and recombination landscape. Production analyses will jointly infer the demographic model using momi2 / dadi from the observed data, rather than assuming it.

---

## Production analytical stack

The full analytical pipeline that will be applied to the empirical $T_0/T_1$ data is described in §C.2, §D.2, and §D.3 of the Research Strategy. The package here is a transparent, simplified reference implementation suitable for substituting in place of empirical preliminary data at the application stage.

| Pipeline component | Production tool | Reference implementation here |
|---|---|---|
| Coalescent simulation under inferred demography | msprime 1.x | numpy Wright-Fisher (this package) |
| Forward-time selection simulation | SLiM 4 | numpy WF with additive selection |
| Local ancestry inference | RFMix2 + Flare (cross-panel concordance) | not implemented (uses true ancestry labels) |
| Demographic inference | momi2, dadi | parameters fixed at biologically plausible priors |
| Ancestry-tract decay analysis | tracts (Gravel 2012), SLiM forward simulation | Poisson recombination on a 1 M chromosome |
| Cross-ancestry colocalization | coloc, hyprcoloc (PI's PLOS ONE pipeline) | not part of this package |

---

## License

MIT. See `LICENSE`. Maintained at github.com/The-ASHES-Laboratory/temporal-admixture-simulation.
