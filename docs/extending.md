# Extending the framework to other admixed populations

The framework as released v1.0 simulates a single admixture pulse (AFR + EUR) under Wright-Fisher dynamics with optional additive selection. The same code generalizes to other admixture scenarios with small modifications.

---

## Multi-source admixture (e.g., Latin American mestizo)

For a three-source admixture (AFR + EUR + NAT), modify `simulate_locus` in `scripts/01_simulate_admixture.py`:

```python
def simulate_locus_3way(p_A, p_E, p_N, alpha_A, alpha_E, Ne, gens, s=0.0):
    alpha_N = 1.0 - alpha_A - alpha_E
    p_M0 = alpha_A * p_A + alpha_E * p_E + alpha_N * p_N
    return wf_trajectory(p_M0, Ne, gens, s=s)
```

Reference panels for three-source inference: 1000G AFR + EUR + AMR; AGVP; Indigenous American panels via Reich Lab AADR.

---

## Multi-pulse admixture (e.g., South Asian ANI / ASI)

For continuous-mixture or multi-pulse models, replace the single-pulse `p_M0` calculation with a discrete-time series of pulses. See Hellenthal et al., *Science,* 2014 for the canonical model.

---

## Variable generation times

`generation_time = 25 y` is the default. For populations with documented different generation times (e.g., shorter for early historical periods), pass `--generations N` adjusted to the local calibration. Sensitivity should be reported in a `notebooks/sensitivity.ipynb`.

---

## Switching to coalescent backend

For production analyses, swap the Wright-Fisher trajectory for an `msprime` simulation under a jointly inferred demographic model:

```python
import msprime
demog = msprime.Demography.from_demes(yaml_path)
ts = msprime.sim_ancestry(samples={"T1": n_T1}, demography=demog, ...)
mts = msprime.sim_mutations(ts, rate=mu)
# compute allele frequencies from mts.genotype_matrix()
```

This is the route to take when the demographic model has been fit (via `momi2` or `dadi`) on real T₀/T₁ data.

---

## Adding ancient samples

`msprime` supports ancient samples directly via the `time` argument to `samples`. Set ancient sample times in generations before present:

```python
ts = msprime.sim_ancestry(
    samples=[
        msprime.SampleSet(n_T1, population="admixed", time=0),
        msprime.SampleSet(n_T0, population="admixed", time=16),  # ~400 y ago at 25 y/gen
    ],
    demography=demog,
    ...
)
```

---

## Worked-example notebooks (planned for v1.1)

- `notebooks/01_african_american_baseline.ipynb` (current default)
- `notebooks/02_mestizo_3way_admixture.ipynb` (planned)
- `notebooks/03_south_asian_multipulse.ipynb` (planned)
- `notebooks/04_european_neolithic_admixture.ipynb` (planned)
