# Companion guide — temporal-admixture-simulation (scripts 01–04, plus 06)

A walkthrough of the simulation pipeline for Jaylin Knight, written to sit
alongside the inline-commented scripts in this `annotated/` folder. It
covers what the pipeline does, the population-genetics reasoning behind each
step, how to run and customize it, how to read each figure panel, a set of
**known inconsistencies** in the current code to be aware of before you
report anything, and where to go when the toy model is no longer enough.

**Two versions live in this repo, and they differ on purpose:**

- **`teaching/annotated/`** (this folder) — the *original* pipeline with only
  comments and docstrings added. Every executable line is identical to the
  first-release scripts, so these reproduce the original figure exactly. Use
  them to **learn** how the pipeline works, line by line.
- **`scripts/`** (repo root) — the *maintained research pipeline*, same code
  with the two modeling fixes and four consistency items applied (see §7 / §7a).
  Use these for any numbers you intend to **report**.

So the annotated copies here intentionally show the *pre-fix* behavior for
teaching, and diffing an annotated script against its `scripts/` counterpart
shows exactly what each fix changed. §7 lists the original issues; §7a explains
how `scripts/` resolves each one.

---

## 1. The big picture

The toolkit exists to defend one study design on paper before any wet-lab
money is spent: **pairing an ancient cohort (T₀) with its modern descendant
cohort (T₁)** and measuring evolution directly across the ~250-year gap. It
answers three questions a reviewer will ask:

1. **Power** — with only a handful of ancient burials at low coverage, can
   we actually detect a real allele-frequency shift? *(script 02 → panel B)*
2. **Separability** — can we tell genuine selection apart from ordinary
   genetic drift in the observed frequency changes? *(script 01 → panel C)*
3. **Ancestry-tract decay** — do recombination-driven tract lengths behave
   as theory predicts, so they can serve as a clock for time-since-admixture?
   *(script 03 → panel D)*

Script 04 assembles the answers into a single four-panel figure.

The whole thing is deliberately small: pure `numpy`/`pandas`/`scipy`, no
`msprime`, no `SLiM`, no compiled dependencies, fully seeded and
reproducible. It is a **teaching and design-stage tool**, not a production
inference engine (see §8).

---

## 2. The pipeline at a glance

```
01_simulate_admixture.py ──▶ data/T0_T1_simulated_frequencies.csv ─┐
02_power_analysis.py     ──▶ data/power_grid.csv ──────────────────┤
03_haplotype_decay.py    ──▶ data/haplotype_decay.csv ─────────────┤
                                                                    ▼
                                          04_generate_figure.py ──▶ figures/preliminary_data_figure.{png,pdf}
```

**Order matters.** Scripts 01–03 are independent of each other and can run
in any order, but all three must finish before 04, which only *reads* their
CSVs. If a CSV is missing, 04 raises `FileNotFoundError`.

Run the full pipeline from the repo root:

```bash
pip install -r requirements.txt          # numpy, pandas, scipy, matplotlib

# Teaching set (this folder) — reproduces the ORIGINAL figure:
python3 teaching/annotated/01_simulate_admixture_annotated.py
python3 teaching/annotated/02_power_analysis_annotated.py
python3 teaching/annotated/03_haplotype_decay_annotated.py
python3 teaching/annotated/04_generate_figure_annotated.py
```

To run the **maintained** pipeline (with the fixes) instead, use `scripts/0X_*.py`
— see the reconciled-defaults run block in §7a. The two sets produce
*different* results by design (that's what §7/§7a document); the annotated set
here is the pre-fix baseline for learning and diffing.

---

## 3. The three-layer mental model (script 01)

**The demographic model (read this first — it drives what T₀ means).**
T₀ is the **African source**: the enslaved Africans trafficked from
continental Africa, treated as unadmixed, with allele frequency `p_A`.
Admixture happens **once, in the Americas**, when that source mixes with the
European enslaver source (`p_E`) to found the admixed descendant line at
`p_M0 = α·p_A + (1−α)·p_E`. That line then drifts forward to the modern
descendant cohort, T₁ (`p1`). So in `main()`, observing T₀ from `p_A` is
**correct** — `delta_obs = p1_obs − p_A_obs` measures the full change from the
African ancestral source to the admixed descendants, and the admixture
deflection `(1−α)(p_E − p_A)` is *signal* (the imprint of the pulse), not
noise. `p_M0` is the descendant line's founding frequency, stored for
reference; it is **not** the T₀ cohort.

Script 01 is the conceptual heart. It keeps three layers strictly separate,
and understanding that separation is most of understanding the toolkit:

| Layer | What it is | Function | Randomness |
|---|---|---|---|
| **Truth** | source frequencies `p_A`, `p_E`, and the admixed start `p_M0 = α·p_A + (1−α)·p_E` | `simulate_locus` | drawn from Beta priors |
| **Evolution** | Wright-Fisher drift (+ optional selection) forward to T₁ | `wf_trajectory` | binomial resampling each generation |
| **Observation** | turning a true frequency into a *noisy measured* one | `sample_frequency` | binomial sampling + call error |

### Wright-Fisher drift (`wf_trajectory`)
Each generation: apply a deterministic selection nudge, then draw the next
generation's allele count as `Binomial(2·Ne, p)`. That binomial resampling
**is** genetic drift — with a finite population the frequency wanders even
with no selection, and it wanders more when `Ne` is smaller. Loss (`p=0`)
and fixation (`p=1`) are absorbing; the loop stops there.

### The selection form
The code uses an allele-level additive form,
`p_sel = p·(1+s) / (1 + s·p)`. With `s=0` it is an identity (pure drift).
This is the intended simple teaching form, **not** the full diploid
genotype-fitness recursion — fine for a design demo, but don't quote its
selection coefficients as if they were diploid `s` values from a production
model.

### The observation model (where aDNA realism lives)
`sample_frequency(p, n, coverage)` has three coverage regimes:

- **≥10×** — clean diploid calls; only binomial sampling noise over `2n` haplotypes.
- **1–10×** — diploid genotype-likelihood calling with a per-read error `eps`
  that ramps from 1 % at 10× to ~6 % at 1×; error can flip ref↔alt both ways.
- **<1×** — **pseudo-haploid**: one random read per individual (denominator `n`,
  not `2n`) and a flat 10 % error. This is the standard strategy for very
  shallow ancient samples.

Note the deliberate asymmetry in `main()`: T₀ is observed as the **ancestral
source** pool (`p_A`) at low coverage, while T₁ is the **evolved admixed**
pool (`p1`) at high coverage — mirroring the real design (degraded aDNA vs.
high-coverage modern saliva WGS).

### Why two Beta priors?
- Neutral loci: `Beta(0.5, 0.5)` — U-shaped, piles mass near 0 and 1, mimics a
  broad realistic site-frequency spectrum.
- Selected loci: `Beta(1.5, 1.5)` — bell-shaped toward intermediate
  frequencies, where selection has the most room to move an allele.

---

## 4. The analytical power calculation (script 02)

Script 02 does **not** simulate loci. It writes the variance of the observed
Δp in closed form and uses the normal approximation, which is why it can
grid finely and run instantly.

The observed Δp between T₀ and T₁ has three independent variances that add:

```
Var(Δp_obs) = Var(drift)            # real evolutionary wobble  (drift_variance)
            + Var(T0 sampling+error)# noise measuring the ancient pool (sampling_variance)
            + Var(T1 sampling+error)# noise measuring the modern pool  (sampling_variance)
```

- `drift_variance(p0, Ne, g) = p0(1−p0)·[1 − (1 − 1/(2Ne))^g]` — the standard
  WF drift-variance accumulation. Few generations or huge `Ne` → ≈0; many
  generations or small `Ne` → saturates near `p0(1−p0)`.
- `sampling_variance` is the closed-form twin of script 01's `sample_frequency`
  — same three coverage regimes, same `eps` ramp, returning variance instead
  of a random draw.
- `power_for_delta` turns `alpha` into a critical Δp cutoff via the two-sided
  normal quantile, then returns the normal mass of a *true* shift beyond that
  cutoff. It makes an explicit **small-shift assumption** (alternative given
  the same variance as the null); this slightly understates variance for very
  large Δp, but that regime is already at power ≈1, so it doesn't matter in
  practice.

The grid swept: `n_T0 ∈ {10,20,30,40,50,75,100}` × `coverage_T0 ∈
{0.5,1,2,4,8}` × `delta_p ∈ {0.02, 0.04, …, 0.40}`. Power should always rise
with bigger Δp and with more samples — the sanity-print pivot at the end lets
you eyeball that.

---

## 5. Ancestry-tract decay (script 03)

Distances are in **Morgans** (1 M = expected 1 crossover/meiosis; 1 cM =
0.01 M). Key facts encoded:

- Crossovers occur as a **Poisson process at rate 1 per Morgan** per meiosis.
- After `g` generations, ancestry-switch points accumulate at rate ≈ `g` per
  Morgan, so the number of switches on a length-`L` chromosome is
  `Poisson(g·L)`.
- Tract lengths are then ≈ **exponential with mean 1/g Morgans** — the "1/g"
  theory curve plotted in panel D.

The algorithm per (generation, replicate): draw `Poisson(g·L)` switch points
uniformly along the chromosome, and the gaps between them (plus the two ends)
are the tracts. Average tract length over `--reps` replicates; also record the
95th percentile as a band. The CSV converts Morgans → cM (×100) because cM is
the conventional reporting unit. Close tracking of the simulated mean to the
1/g line is the validation.

This is the design rationale for a *paired* design: tract length is a
molecular clock for time-since-admixture, and two time points pin the decay
curve down directly.

---

## 6. Reading the figure (script 04)

- **Panel A** — hand-drawn schematic, no data. All the numbers in it
  (`~194 burials`, `63 enrolled / 11×`, `~10 generations`) are **hard-coded
  strings** inside `panel_A`; edit them there if your design changes.
- **Panel B** — power vs. T₀ sample size at fixed 2× coverage, one curve per
  Δp. The dotted line marks 80 % power. *(See the Panel B artifact in §7.)*
- **Panel C** — density histograms of observed Δp: neutral (centered on 0) vs.
  selected (shifted positive). Visual separation = the design can distinguish
  selection from drift; overlap = it cannot, at these parameters.
- **Panel D** — simulated mean tract length (points), a 95th-percentile band,
  and the 1/g theory curve (dashed), on a log y-axis. The red dotted vertical
  line marks the T₀→T₁ interval (hard-coded at generation 16).

---

## 6a. The variant panel (script 06)

`06_build_variant_panel.py` is **not** part of the simulation pipeline — it's
a data-provenance scaffold. It serializes a hand-curated list of ~variants
(the `ROWS` literal) to `data/curated_variant_panel.csv`, the panel Aim 3.1
will actually measure T₀/T₁ allele frequencies over. No randomness, no
population genetics — it just writes the committed record of *which* loci the
lab chose and *where each came from*.

- **Each row has 12 fields** in a fixed order: Gene, Chr, Variant, Allele
  change, Category/phenotype, Source, Anchor citation, MAF_EUR, MAF_AFR,
  Population emphasis, Curator note, Priority. The header in `main()` must stay
  aligned with that tuple order. MAF fields are **strings** (some are `n/a`),
  so any downstream numeric use must cast and handle `n/a`.
- **Sources** span GWAS Catalog anchor phenotypes (BMI, T2D, hypertension,
  stroke, asthma), PharmGKB Tier-1 pharmacogenomics, ClinVar P/LP variants
  with AFR MAF > 0.5%, immune hotspots (HLA/KIR/TLR/IL), lipids, and
  ancestry-informative markers. Loci directly relevant to the dissertation's
  disease phenotypes are here — e.g. **APOL1 G1/G2** (CKD, AFR-specific) and
  the **HLA-DQ** class — so this file is where the disease-risk SNP list lives.
- **`--fill-to-500`** (opt-in) pads the curated seed with `TBD` placeholder
  rows up to 500, to mock up the final panel size; the default writes only the
  curated seed. The committed CSV is the unpadded seed.
- **Count discrepancy to be aware of:** the docstring says "138-row seed" but
  `ROWS` actually holds **139** tuples, so a default run writes 139 data rows.
  Flagged in the annotated copy, left uncorrected to keep it byte-identical;
  reconcile the "138" if it's cited anywhere.

---

## 7. Known inconsistencies in the current code

None of these break execution, but each will bite you if you report numbers
without deciding on them first. I left a short pointer at each spot in the
annotated code.

> **All four are now RESOLVED in `scripts/`** (see §7a): the maintained scripts
> default to `--generations 16`, script 02 defaults to `--alpha 1e-3` and steps
> Δp by 0.01, and the Panel A caption reads "~16 generations". This §7 list
> describes the ORIGINAL behavior, preserved in the `teaching/annotated/` copies
> so they still reproduce the original figure. Use it as the before/after
> reference against the live `scripts/`.

1. **`--generations` default: 10 (code) vs. 16 (docs).** Scripts 01 and 02
   default to `--generations 10`; `docs/parameters.md` states 16 (mid-18th-
   century pulse at 25 y/gen). **Pick one and pass it explicitly** on every
   run you intend to report, e.g. `--generations 16`.

2. **`--alpha` default in script 02: 5e-5 (code) vs. 1e-3 (docs).** The value
   that actually runs is `5e-5`, and that is what Panel B's axis label
   reports (it reads the value back from the CSV, so the label is honest).
   The README and script 02's own docstring say `1e-3`. Set `--alpha`
   explicitly to remove the ambiguity.

3. **The generation interval is stated in three places that disagree.**
   Panel A caption says "~10 generations", Panel D's marker is drawn at
   generation 16, and the code default is 10. If you change the interval,
   you must update **both** the `panel_A` caption string and the `16` in
   `panel_D` by hand — neither is read from the data or CLI.

4. **Panel B "staircase" artifact (a real plotting bug).** Script 02's Δp
   grid is `0.02, 0.04, …, 0.40` (even hundredths only), but Panel B asks for
   curves at Δp = **0.15** and **0.25**, which aren't on the grid. The
   fallback fuzzy match (`abs(Δp − target) < 0.011`) is *wider than the grid
   half-spacing*, so it matches **two** neighbors at once (0.14 **and** 0.16
   for the 0.15 curve; 0.24 **and** 0.26 for 0.25). Those two levels get
   interleaved into one line, producing the zig-zag you can see on the teal
   and light-green curves. **Fix (pick one):**
   - make the grids agree — use `np.arange(0.01, 0.41, 0.01)` in script 02; or
   - request only on-grid values in `panel_B` (e.g. 0.10, 0.20, 0.30, 0.40); or
   - tighten the tolerance below the grid half-spacing (`< 0.01`) so a missing
     Δp is skipped cleanly instead of double-matched.

---

## 7a. What the maintained `scripts/` fix (behavioral changes)

The scripts in `scripts/` **change behavior** relative to the annotated
teaching copies, to fix two modeling issues (the Panel C prior confound and
the ancestry-switch rate) and to fold in the four §7 consistency items. The
annotated set here is untouched (it still reproduces the original figure);
`scripts/` is where the science is improved. The changes cover all four
pipeline scripts (01, 02, 03, 04). Diff any `teaching/annotated/0X_..._annotated.py`
against its `scripts/0X_....py` counterpart to see exactly what moved.

**`scripts/01_simulate_admixture.py` — shared source prior.**
The original drew neutral-locus source frequencies from `Beta(0.5,0.5)` but
selected-locus ones from `Beta(1.5,1.5)`. Different-variance priors mean the
neutral and selected `delta_obs` distributions differ in spread *even at
s=0*, so part of Panel C's apparent separability was the prior, not
selection. The corrected script draws **both** groups from one shared prior,
exposed as `--prior-a` / `--prior-b` (default `Beta(1.5,1.5)`), so the
selection coefficient is the only systematic difference. Verified effect
(generations=16): neutral centers at ~0 (sd ≈ 0.084) while selected shifts to
mean ≈ +0.094 — an honest selection signal. Nothing else changed; the
demographic model (T₀ = African source `p_A`) is intact.

**`scripts/03_haplotype_decay.py` — ancestry-aware tracts.**
The original counted every crossover as an ancestry switch (rate `g` per
Morgan) and validated against `1/g`. But only a fraction `2α(1−α)` of
crossovers fall between different-ancestry segments and actually break an
*ancestry* tract, so the true ancestry-switch rate is `2α(1−α)·g`. The
corrected script draws crossovers as before, assigns each segment an ancestry
(African w.p. α), **merges adjacent same-ancestry segments**, and measures
African and European tracts **separately**:

| ancestry | mean tract, Morgans | theory line, cM |
|---|---|---|
| African (major) | `1/((1−α)g)` | `100/((1−α)g)` |
| European (minor) | `1/(αg)`     | `100/(αg)` |

New CLI: `--alpha` (default 0.80, matched to script 01). Aggregation pools
individual tracts across replicates; the band is the 5th–95th percentile of
the tract-length distribution per ancestry. **Finite-chromosome note (read
this before quoting absolute tract lengths):** on the default 1-Morgan
chromosome no tract can exceed 100 cM, so the simulated mean is biased *below*
theory, and the bias is worse for the longer (African) tracts. From the
script's own output at α=0.8: the **African (major)** mean-to-theory ratio
rises only from ~0.17 at g=1 (~83% below theory) to ~0.80 at g=20 (~20%
below). The deviation is largest at low g — about 83/72/63/56% below theory at
g=1/2/3/4 — then eases into a roughly 20–50%-below band from g≈5 onward (ratio
0.51→0.80); it never fully tracks its `1/((1−α)g)` line on a 1-Morgan
chromosome. The **European (minor)** curve recovers much faster
(~0.43 at g=1, ~0.78 by g=5, ~0.90–0.95 by g≥10) and effectively tracks its
`1/(αg)` line by the g≈16 interval. The *shape* of decay is correct for both,
and the model itself is exact — on a 50-Morgan chromosome both ancestries
converge to theory almost exactly (African 62.3 vs 62.5 cM at g=8) — but the
absolute African mean on a single chromosome is truncation-suppressed. Raising
`--chrom-length-M` reduces (but does not eliminate) the low-g bias: at 3
Morgans the African ratio is still only ~0.39 at g=1 and ~0.54 at g=2, because
the African theory tract (~5 Morgans at g=1) is longer than any physically
representative single chromosome. What a longer chromosome *does* fix is the
regime that matters — at the **g=16 interval**, 3 Morgans brings African to
~0.91 of theory (up from ~0.77 at 1 Morgan) and European to ~0.97. Full
recovery across all g only appears on an unphysically long chromosome (the 50-
Morgan convergence check).

**`scripts/02_power_analysis.py`** folds in the consistency fixes
that were previously documented-only (see the §7 note): `--generations` default
16, `--alpha` default 1e-3, and a Δp grid stepped by 0.01 so 0.15 and 0.25 are
on the grid. The statistical model is unchanged.

**`scripts/04_generate_figure.py`** reads the corrected CSVs and
redraws all four panels consistently: Panel C is now honest (shared prior),
Panel D is per-ancestry (four lines) with a finite-chromosome caption, Panel A
now reads "~16 generations (~400 y)", and Panel B matches Δp=0.15/0.25 on the
grid exactly (the fuzzy 0.011 fallback that caused the staircase is removed).
The deliverable figure is rendered with `--chrom-length-M 3`, whose title
states the length; the African curve tracks theory closely by the g=16
interval while the honest low-g truncation remains visible.

Run the maintained pipeline (defaults already reconciled, so most flags are
optional — shown here for clarity):

```bash
python3 scripts/01_simulate_admixture.py                        # --generations 16 is now the default
python3 scripts/02_power_analysis.py                            # --generations 16, --alpha 1e-3 defaults
python3 scripts/03_haplotype_decay.py --alpha 0.80 --chrom-length-M 3.0
python3 scripts/04_generate_figure.py --alpha 0.80 --interval-gen 16 --chrom-length-M 3.0
```

---

## 8. Customizing for your design

Every knob is a command-line flag — you never edit code to change a
parameter. To retarget the whole pipeline, pass the same design flags to each
script. Example (a 16-generation design with 30 ancient samples at 1×):

```bash
python3 annotated/01_simulate_admixture_annotated.py --generations 16 --n-T0 30 --coverage-T0 1.0
python3 annotated/02_power_analysis_annotated.py     --generations 16 --coverage-T1 11 --alpha 1e-3
python3 annotated/03_haplotype_decay_annotated.py    --generations 20
python3 annotated/04_generate_figure_annotated.py
```

### Flag reference

**01_simulate_admixture** — `--n-loci-neutral` (4000), `--n-loci-selected`
(200), `--Ne` (8000), `--generations` (10), `--alpha` (0.80, African ancestry
proportion), `--n-T0` (50), `--n-T1` (63), `--coverage-T0` (2.0),
`--coverage-T1` (11.0), `--out`.

**02_power_analysis** — `--Ne` (8000), `--generations` (10), `--alpha`
(**5e-5** in code), `--p-mean` (0.30, baseline frequency for the variance
calc), `--n-T1` (63), `--coverage-T1` (11.0), `--out`. *(The n_T0, coverage_T0,
and Δp grids are defined inside `main()`, not exposed as flags — edit there to
change the swept ranges.)*

**03_haplotype_decay** — `--generations` (20), `--chrom-length-M` (1.0 M =
100 cM), `--reps` (400), `--out`.

**04_generate_figure** — `--freqs`, `--power`, `--decay` (input CSV paths,
must match the `--out` of 01–03), `--out-png`, `--out-pdf`.

### For a sensitivity analysis
Sweep `--generations` (say 8–20) or `--alpha`, re-run 01–02, and re-render 04.
Because everything is seeded, differences between runs come only from the
parameters you changed, not from run-to-run randomness.

### Beyond the single AFR+EUR pulse
`docs/extending.md` sketches how the model generalizes — three-source
admixture (adding an `alpha_N`/`p_N` term to `simulate_locus`), multi-pulse
models, variable generation times, and the `msprime` coalescent backend. All
require editing `simulate_locus`; the single-pulse form in this release is the
African-American baseline. Note that `docs/extending.md`'s `msprime` example
places ancient samples at `time=16` (generations before present, ~400 y at
25 y/gen), consistent with the generation-16 interval in `docs/parameters.md`
and item 1 above — a reminder to settle on one interval value before
reporting.

---

## 9. A note on reproducibility (and one gotcha)

Each script seeds one generator at import time
(`np.random.default_rng(SEED)`) and never reseeds. Same code + same numpy
version → identical output, every time.

**The gotcha:** the RNG is shared state within a script. If you add, remove,
or reorder any `RNG.<draw>()` call, every random number *after* it shifts —
so, for example, editing the selected-loci loop in script 01 will also change
the neutral loci, because they draw from the same stream. That's expected. If
you want a block to be reproducible in isolation, give it its own generator
(`rng = np.random.default_rng(my_seed)`).

Note also that output is byte-reproducible **on the same numpy version**;
different numpy releases can change random-stream or floating-point details.
(This environment ran numpy 2.4.6 / pandas 2.3.3 / scipy 1.17.1 /
matplotlib 3.11.0; `requirements.txt` floors are numpy≥1.26, pandas≥2.0,
scipy≥1.11, matplotlib≥3.7.)

---

## 10. Where this toy model ends and production tooling begins

This is a **design-stage / teaching** tool. For inference on real data, the
README (and the Research Strategy) call for the canonical replacements:

- **`01` (Wright-Fisher trajectory)** → `msprime` coalescent simulation under
  a jointly inferred demographic model (e.g. from `momi2` or `dadi`).
- **`02` (analytical power)** → empirical permutation testing on the actual
  T₀/T₁ allele-frequency data.
- **`03` (Poisson-recombination tracts)** → `tracts` (Gravel 2012) or forward-
  time simulation in `SLiM` under the inferred demographic history.

The numpy reference here is for building intuition, defending the design, and
proof-of-concept — not for the final claims. Keep the wet-lab/computational
gates clear (aDNA library-prep QC first), and treat any small-sample selection
result as preliminary until the production tools confirm it.
