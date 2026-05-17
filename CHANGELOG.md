# Changelog

All notable changes to this project will be documented in this file. Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to semantic versioning.

## [Unreleased]

### Planned
- Worked examples for Latin American mestizo (AFR + EUR + NAT) and South Asian (ANI + ASI) admixture scenarios.
- Optional msprime-based coalescent backend (currently transparent-numpy reference only).
- SLiM forward-time cross-validation harness.

## [1.0] - 2026-05

### Added
- Wright-Fisher T₀/T₁ simulation with additive selection (`scripts/01_simulate_admixture.py`).
- Analytical power grid across (T₀ N, T₀ coverage, Δp) (`scripts/02_power_analysis.py`).
- Ancestry-tract decay simulation under Poisson recombination (`scripts/03_haplotype_decay.py`).
- Four-panel publication figure generator (`scripts/04_generate_figure.py`).
- Optional curated variant-panel scaffold for GWAS Catalog + ClinVar + PharmGKB queries (`scripts/06_build_variant_panel.py`).
- Reproducibility scaffolding: seeded RNG, deterministic outputs.
