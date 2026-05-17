# Contributing

This repository is part of an active research program in the ASHES Laboratory, NC State University. Contributions are welcome via pull request after the v1.0 release.

## Issues

Use GitHub Issues for:

- Bug reports (with a minimal reproducible example)
- Parameter or demographic-model questions
- Requests to extend the framework to other admixture scenarios

Tag issues with one of `bug`, `enhancement`, `documentation`, `parameters`, `extension`.

## Pull requests

1. Fork and create a topic branch named `feature/short-description`.
2. Add or update tests so CI continues to reproduce the published figure exactly.
3. Run `python3 scripts/04_generate_figure.py` locally and confirm the output matches `figures/preliminary_data_figure.png` byte-for-byte (deterministic via seeded RNG).
4. Update `CHANGELOG.md`.
5. Open a PR against `main`.

## Coding style

- Python 3.10+, type hints where helpful (not enforced).
- Black formatting, default settings.
- Each script is a CLI with `argparse`; defaults reproduce the published figure.
- Random seeds are set at module top; never call `np.random.seed` inside functions.

## Data deposits

Data files in `data/` are versioned and reproducible. Do not commit large binary outputs; if a deposit-size dataset is generated, push it to Zenodo and reference it from `docs/parameters.md`.

## Community-engaged research note

This software supports research with a documented descendant-community partnership. Contributions that propose extending the framework to additional descendant lineages should include a brief note on the community-engagement framework that will support the proposed extension.
