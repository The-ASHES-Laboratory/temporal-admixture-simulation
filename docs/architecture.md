# Code architecture

The package is intentionally simple: four CLI scripts, three data outputs, one figure. No package layout, no setup.py. Everything is reproducible from `python3 scripts/<N>_*.py` with sensible defaults.

---

## Module map

```
01_simulate_admixture.py
  ├── wf_trajectory(p0, Ne, generations, s)        # Wright-Fisher with selection
  ├── simulate_locus(p_A, p_E, alpha, Ne, gens, s) # admixture pulse + drift
  ├── sample_frequency(p, n, coverage)             # observation model
  └── main()                                       # CLI; writes data/T0_T1_simulated_frequencies.csv

02_power_analysis.py
  ├── sampling_variance(p, n, coverage)            # observation variance
  ├── drift_variance(p0, Ne, generations)          # WF drift variance closed form
  ├── power_for_delta(delta, ...)                  # analytical two-sided power
  └── main()                                       # CLI; writes data/power_grid.csv

03_simulate_haplotype_decay.py
  ├── simulate_one_chromosome(generations, L, reps)
  └── main()                                       # CLI; writes data/haplotype_decay.csv

04_generate_figure.py
  ├── panel_A(ax)                                  # T0/T1 design schematic
  ├── panel_B(ax, power_grid_csv)                  # power curves
  ├── panel_C(ax, freqs_csv)                       # drift vs selection
  ├── panel_D(ax, decay_csv)                       # ancestry-tract decay
  └── main()                                       # CLI; writes figures/preliminary_data_figure.{png,pdf}
```

---

## Determinism

Every script sets a fixed seed at module import time using `np.random.default_rng(SEED)` and does not reseed inside functions. This makes outputs byte-deterministic across runs on the same numpy version. The CI workflow checks the output figure hash against a stored reference.

| Script | Seed |
|---|---|
| 01_simulate_admixture.py | 20260513 |
| 02_power_analysis.py | 20260514 |
| 03_simulate_haplotype_decay.py | 20260515 |
| 04_generate_figure.py | (no RNG) |

---

## Why numpy instead of msprime

`msprime` is the right tool for production inference, but it adds a heavy compile-time dependency that makes the simulation framework less accessible to reviewers and contributors. The Wright-Fisher implementation here is a transparent reference that runs on any Python environment with numpy. The mathematical results agree with `msprime` for the parameter ranges tested.

For production analyses on real T₀/T₁ data, the analyst replaces `simulate_locus` with an `msprime` coalescent simulation under the jointly inferred demographic model. See `docs/extending.md`.

---

## Computational profile

End-to-end reproduction of Figure 1 takes about 90 seconds on a 2024 laptop:

| Script | Wall time |
|---|---|
| 01_simulate_admixture.py | ~30 s |
| 02_power_analysis.py | ~5 s |
| 03_simulate_haplotype_decay.py | ~45 s |
| 04_generate_figure.py | ~10 s |

Memory peak under 200 MB. No GPU required.
