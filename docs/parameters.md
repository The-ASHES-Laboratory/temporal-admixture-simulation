# Parameter rationale and citations

This document explains the demographic, statistical, and aDNA-recovery parameter choices in the simulation framework, with citations.

---

## Demographic parameters

| Parameter | Default | Rationale | Citation |
|---|---|---|---|
| Effective population size $N_e$ | 8,000 | Standard prior for African-descended founder populations in the Americas. | Gravel et al., *PNAS,* 2011; Tishkoff et al., *Science,* 2009 |
| Generations post-admixture | 16 | Mid-18th century admixture pulse, generation time 25 y. | Standard convention for African-American demographic-history inference (Bryc et al., *AJHG,* 2015) |
| African ancestry proportion $\alpha$ | 0.80 | Reflects elevated African ancestry expected for rural Piedmont lineage with limited 20th-century out-migration. Sensitivity is preserved for $\alpha \in [0.65, 0.90]$ because drift dominates for sub-pulse contributions. | Bryc et al., *AJHG,* 2015 |

---

## Sampling and coverage parameters

| Parameter | Default | Rationale | Citation |
|---|---|---|---|
| $T_0$ sample size | 10-100 (grid) | Brackets plausible burial-soil aDNA recovery yields at the Hillsborough site. | Empirically anchored on NYABG yields (Clinton & Jackson, *ISME Communications,* 2025) |
| $T_0$ coverage | 0.5-8x (grid) | Spans low-coverage aDNA (pseudo-haploid calling) through moderate coverage (diploid genotype likelihoods). | Standard aDNA population-genetic conventions (Mathieson et al., *Nature,* 2015) |
| $T_1$ sample size | 63 | Hillsborough Legacy Project enrolled cohort. | This study (IRB #27626) |
| $T_1$ coverage | 11x | NovaSeq X Plus, 3 lanes, target mean autosomal coverage per individual. | Sequencing partner specification (Admera Health) |

---

## Selection and significance parameters

| Parameter | Default | Rationale | Citation |
|---|---|---|---|
| Selection coefficient $s$ for "selected" loci | Uniform[0.01, 0.05] | Realistic positive-selection range for human cardiometabolic, immune, and metabolic variants on recent timescales. | Field et al., *Science,* 2016 (modern positive selection); Schrider & Kern, *Mol Biol Evol,* 2017 |
| Significance threshold $\alpha$ | $10^{-3}$ | FDR-adjusted per-test threshold for ~500 curated loci at $q < 0.05$ (Benjamini-Hochberg). | Standard FDR convention |

---

## aDNA authentication parameters

| Threshold | Default | Citation |
|---|---|---|
| C→T 5'-end damage rate | > 10% | Briggs et al., *PNAS,* 2007 |
| Fragment-length distribution peak | < 100 bp | Sawyer et al., *PLOS ONE,* 2012 |
| Mitochondrial contamination | < 5% via `contamMix` | Fu et al., *Curr Biol,* 2013 |
| Nuclear contamination | via `ANGSD -doAncError` | Renaud et al., *Bioinformatics,* 2015 |

---

## Relatedness and ROH analysis

| Tool | Use | Citation |
|---|---|---|
| `hapROH` | Runs-of-homozygosity in aDNA | Ringbauer et al., *Nat Commun,* 2021 |
| `KIN` | Relatedness in low-coverage aDNA, validated to 0.5× | Popli et al., *Genome Biol,* 2023 |
| `READv2` | Independent cross-validation of relatedness | Monroy Kuhn et al. (preprint), Popli et al., 2023 |

---

## Local-ancestry inference

| Tool | Reference panels | Citation |
|---|---|---|
| `RFMix2` | 1000G, AGVP, H3Africa | Maples et al., *AJHG,* 2013 |
| `Flare` | Scales to >100k haplotypes; low-coverage capable | Browning et al., *AJHG,* 2023 |
| AADR | Allen Ancient DNA Resource v54+ | Mallick et al., *Sci Data,* 2024 |

---

## Demographic-model inference (production)

| Tool | Use | Citation |
|---|---|---|
| `msprime` | Coalescent simulation under inferred history | Baumdicker et al., *Genetics,* 2022 |
| `SLiM` | Forward-time cross-validation | Haller & Messer, *Mol Biol Evol,* 2019 |
| `momi2` | Multi-population demographic inference | Kamm et al., *J Am Stat Assoc,* 2020 |
| `dadi` | Site-frequency-spectrum demographic inference | Gutenkunst et al., *PLOS Genet,* 2009 |
