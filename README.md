# des-drug-density

Reproducible code and source-linked data for theoretical drug density in six contemporary coronary drug-eluting stent systems.

[![CI](https://github.com/adityaamiddha/des-drug-density/actions/workflows/ci.yml/badge.svg)](https://github.com/adityaamiddha/des-drug-density/actions/workflows/ci.yml)
[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.TODO.svg)](https://doi.org/10.5281/zenodo.TODO)

> **Paper:** *Effect of Overexpansion and Design-Family Transitions on Theoretical Drug Density in Six Contemporary Coronary Drug-Eluting Stent Systems.*
> Dinkar Bhasin (Department of Cardiology, PGIMER Chandigarh), Aditya Midha, Mukesh Singh.

## What this repository does

It reproduces every number, table and figure of the paper from labeled manufacturer and U.S. FDA data. One command rebuilds everything offline, and an automated test suite asserts every value reported in the paper.

## The metric in plain words

**Theoretical drug density** is the labeled drug mass divided by the modeled luminal surface area:

ρ = M / (π D L)

Here M is the labeled drug mass, and D and L are the final stent diameter and length. The reference area is the lateral surface of an ideal cylinder, not the stent's metal surface. Densities are computed in µg/mm² and reported in µg/cm².

> **Caveat.** This is a geometric quantity derived from labeling. It does **not** measure drug uptake by the vessel wall, drug release kinetics, tissue concentration, safety or clinical outcomes, and no such claims should be drawn from it.

## Quick start

```bash
pip install -r requirements.txt -e .
make all
```

`make all` validates the data, writes the tables to `results/tables/` and the figures to `results/figures/`, then runs the tests. You can also run `python -m desdensity.run_all` directly. No network access is needed at runtime.

Reference environment: Python 3.13 with numpy 2.5.3, scipy 1.18.1, matplotlib 3.11.2 and pandas 3.1.2. CI runs on Python 3.10 to 3.13. See [`requirements.txt`](requirements.txt) for the pins used on older Python versions.

## Repository map

```
data/                 drug_mass_matrix.csv (250 rows), expansion_limits.csv, platforms.csv, SOURCES.md
src/desdensity/       data.py, geometry.py (Eq. 1-14), analyses.py, uncertainty.py (Eq. 15-19),
                      tables.py, figures.py, run_all.py
results/tables/       generated CSV + booktabs .tex snippets
results/figures/      generated PNG (400 dpi) + PDF
tests/                test_data.py, test_geometry.py, test_paper_values.py, test_uncertainty.py
docs/methods.md       plain-language explanation of each equation
```

## Data provenance

* [`data/drug_mass_matrix.csv`](data/drug_mass_matrix.csv) has one row per diameter–length combination with published drug content: XIENCE 56, ONYX 73, SYNERGY 67 and ORSIRO 54 rows (250 in total). Each row carries a `source_id` and a `source_location`.
* [`data/SOURCES.md`](data/SOURCES.md) gives the full citation for each `source_id`, including the availability rules and the open TODO items.
* Availability rules: ONYX 2.00 mm is labeled only at 8–30 mm, and the ONYX XL family only at 12–30 mm. SYNERGY 2.25 mm has no 48 mm length, and SYNERGY 4.50/5.00 mm have no 38 or 48 mm lengths.
* Within a design family, every diameter has the same drug mass at a given length. `desdensity.data.validate` enforces this and the other dataset rules.

## Mapping from paper to code

| Paper | Function | Output (`results/`) |
|---|---|---|
| Sec. II-G worked example | `geometry.density`, `dilution`, `deficit`, `extra_drug` | tested in `tests/test_geometry.py` |
| Fig. 1 (workflow) | hand-drawn by the authors; not generated | `figures/fig_workflow.png` (**TODO: add**) |
| Results III-A, Fig. 2 | `analyses.nominal_density` | `tables/nominal_density.csv`, `figures/fig_density.*` |
| Table II | `analyses.table2_boundaries`, `table2_summary` | `tables/table2_boundaries.csv`, `table2_summary.csv`, `table2.tex` |
| Table III | `analyses.table3_limits` | `tables/table3_limits.csv`, `table3.tex` |
| Fig. 3 | `analyses.fig3_families` | `tables/fig3_families.csv`, `figures/fig_families.*` |
| Table IV | `analyses.table4_linear` | `tables/table4_linear.csv`, `table4.tex` |
| Table V | `analyses.table5_derived`, `table5_summary` | `tables/table5_derived.csv`, `table5_summary.csv`, `table5.tex` |
| Results III-H, Fig. 4 | `uncertainty.run_monte_carlo`, `mc_boundary_summary` | `tables/mc_base.csv`, `mc_base_summary.csv`, `mc_single_stent.csv`, `figures/fig_mc.*` |
| Table VI | `uncertainty.table6_sensitivity`, `analytic_vs_mc` | `tables/table6_sensitivity.csv`, `table6.tex`, `analytic_vs_mc.csv`, `mc_high.csv` |

## Assumptions

* Stents are deployed at nominal labeled length (except where foreshortening is modeled explicitly).
* No coating loss during delivery or expansion: the full labeled drug mass is present.
* The reference surface is an ideal cylinder of diameter D and length L.
* Uncertainty analysis: independent normal perturbations of mass (σ = 5%), diameter (σ = 0.10 mm) and length (σ = 2%) in the base case, with low and high scenarios at half and double these values. These distributions are assumptions, not measured tolerances.
* Monte Carlo: N = 100,000 per matched length, `numpy.random.default_rng(2026)`, with the fixed draw order documented in `uncertainty.run_monte_carlo`. The high-scenario cross-check uses a fresh generator with the same seed and draw order.
* XIENCE uses the Skypoint medium-family limit (5.75 mm) by default. Sierra (5.50 mm) is reported separately in Table III.

## How to cite

Please cite the paper and the archived software release (see [`CITATION.cff`](CITATION.cff)):

> Bhasin D, Midha A, Singh M. Effect of Overexpansion and Design-Family Transitions on Theoretical Drug Density in Six Contemporary Coronary Drug-Eluting Stent Systems. *TODO: journal*, 2026.
> Software: des-drug-density v1.0.0, Zenodo, doi:10.5281/zenodo.TODO.

## License

Code: [MIT](LICENSE). Data (`data/`): [CC BY 4.0](LICENSE-DATA). Product names are trademarks of their respective owners and are used for identification only.

## Contact / authors

Dinkar Bhasin, Department of Cardiology, PGIMER Chandigarh. Aditya Midha. Mukesh Singh. *TODO: corresponding-author contact.*

## Open items

1. Document numbers and revisions for the XIENCE Sierra, XIENCE Skypoint and Onyx Frontier IFUs.
2. XIENCE Skypoint 4.50/5.00 mm drug masses (not in the FDA safety summary). If added, they form a new family and likely a new 4.00 → 4.50 boundary. All analyses and tests must then be rerun and updated.
3. Page number in FDA SSED P160043/S058B for crowns per revolution.
4. Zenodo DOI (minted by the v1.0.0 release).
5. Add the authors' `fig_workflow.png` and `methodology_workflow.drawio` to `results/figures/` and `docs/`.
