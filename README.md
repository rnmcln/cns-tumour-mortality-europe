# Sensitivity of CNS tumour mortality trends and country comparisons to ICD-10 case definitions in 26 European countries, 2003–22: a population-based study

Analysis code and documentation for the study of the same title.

**Authors**

Aaron Lawson McLean (ORCID 0000-0001-5528-6905)<sup>1,2</sup>, Julian Kahr<sup>1,2</sup>, Anne Neumeister<sup>1,2</sup>, Christian Senft<sup>1,2</sup>, Marcel A. Kamp<sup>3,4</sup>

1. Department of Neurosurgery, Jena University Hospital, Friedrich Schiller University Jena, Jena, Germany
2. Comprehensive Cancer Centre Central Germany, Jena Campus, Jena, Germany
3. Centre for Palliative and Neuro-Palliative Care, Faculty of Health Sciences Brandenburg, Brandenburg Medical School Theodor Fontane, Rüdersdorf bei Berlin, Germany
4. Department for Palliative and Neuro-Palliative Care, Immanuel Clinic Rüdersdorf, Rüdersdorf bei Berlin, Germany

**Correspondence:** Aaron Lawson McLean, Computational Neuro-Oncology and Health Intelligence Lab, Department of Neurosurgery, Jena University Hospital, Friedrich Schiller University Jena, Am Klinikum 1, 07747 Jena, Germany. aaron.lawsonmclean@med.uni-jena.de

**Protocol:** version 1.0, deposited on Zenodo before the main analysis, [doi:10.5281/zenodo.23797629](https://doi.org/10.5281/zenodo.23797629). A copy is in `protocol/`.

## Summary

European statistics on central nervous system (CNS) tumour mortality use the malignant ICD-10 codes C70–C72. Deaths assigned benign or uncertain-behaviour codes (D32–D33, D42–D43) fall outside this definition, and the code assigned depends partly on certification and coding. The study examined how trends and country comparisons of CNS tumour mortality change when these code groups are included.

Using WHO vital registration data for 26 countries, age-standardised mortality (2013 European Standard Population) between 2003–05 and 2020–22 was compared for malignant codes and for a combined CNS-code outcome (C70–C72, D32–D33, D42–D43), with paired intervals from Poisson simulation, and countries were ranked on each outcome. The change in malignant deaths was decomposed into population size, age structure and rate components; deaths were compared with cancer registrations in England and Belgium; anatomically matched brain codes and ONS bridge-coding data for England and Wales were analysed; and projection models were evaluated out of sample.

The combined-code rate fell from 8.92 to 8.32 per 100,000, whereas the malignant rate changed little (6.69 and 6.64); the paired difference in absolute change was −0.55 per 100,000 (95% interval −0.58 to −0.52). In France, Italy and the UK, the two rates moved in opposite directions, and Italy and the Netherlands ranked 20th and 23rd of 23 countries on malignant codes and 6th and 9th on combined codes. The divergence was driven chiefly by declining mortality assigned D43 and was also present for anatomically matched brain codes. Malignant deaths increased from 28,767 to 34,547 per year; population size and age structure contributed +6,278, more than the whole increase.

All numbers above are produced by the code in this repository; the tables that contain them are listed under [Outputs](#outputs).

## Repository structure

```
protocol/                      protocol v1.0 (md, pdf); country sets; published list of deviations
scripts/                       analysis pipeline (Python and R), numbered in run order
scripts/config.py              paths, country lists, ICD-10 code groups, age groups, seeds
scripts/lib/                   shared functions (data access, decomposition, rate methods, projection models)
data/README.md                 how to reconstruct the source data
data/SHA256SUMS_raw_inputs.txt checksums of the source files used for the published analysis
data/raw/metadata/additional_coding_changes.csv
                               coding changes in the UK and Germany compiled from national sources (authors' compilation)
run_all.sh                     runs the full pipeline
requirements.txt               Python packages
R_packages.txt                 R packages and system tools
```

No source data are included, because they are published by third parties under their own terms. `data/README.md` lists every source file, where to obtain it and how the scripts use it.

## Reproducing the analysis

1. Install Python 3.13 with the package versions in `requirements.txt`, and R 4.3 with the packages in `R_packages.txt` (INLA and BAPC are not on CRAN; see the links in that file). Step 17f needs `pdftotext` from poppler-utils.
2. Obtain the source data, either automatically:

   ```
   ./run_all.sh --fetch
   ```

   which downloads all files into `data/raw/` and then runs the analysis, or manually as described in `data/README.md`, followed by

   ```
   ./run_all.sh
   ```

3. Compare the downloaded files with `data/SHA256SUMS_raw_inputs.txt` (`sha256sum -c data/SHA256SUMS_raw_inputs.txt` from the repository root). Files that are updated by their publishers (see `data/README.md`) may differ from the versions used for the published analysis.

A full run from the source files took about 21 minutes in a test on a single core, most of it in the R models (steps 12 and 16).

### Pipeline steps

| Step | Script | Content |
|---|---|---|
| 1 | `01_fetch_who_mdb.py` | WHO Mortality Database: download and long-format extract for the study countries |
| 2 | `02_fetch_eurostat.py`, `02b_fetch_europop2025.py`, `02b_fetch_unwpp_metadata.py`, `02c_fetch_registries.py`, `02d_fetch_ons.py` | Eurostat deaths, populations, projections and life expectancy; EUROPOP2025; UN World Population Prospects 2024; Eurostat coding metadata; ONS and Belgian Cancer Registry files; ONS deaths of residents of England, UK mid-year estimates and dual-coding datasets |
| 3 | `03_harmonise.py` | harmonised deaths and populations by country, year, sex and five-year age group |
| 4–5 | `04_pilot.py`, `05_pilot_figures.py` | feasibility pilot run before protocol deposition (not part of `run_all.sh`) |
| 6 | `06_coding_metadata.py` | coding systems and change years from the Eurostat metadata |
| 7 | `07_country_sets.py` | country sets for the primary and secondary analyses |
| 8–9 | `08_extract_who_detail.py`, `09_build_panel.py` | ICD-10 subcode detail; analysis panel |
| 10 | `10_coding_changes.py` | documented coding changes per country |
| 11 | `11_decomposition.py` | decomposition of the change in deaths (Das Gupta / Shapley), with bootstrap intervals |
| 11b | `check_decomposition.py` | independent recomputation of the primary decomposition from the analysis panel, without the shared decomposition functions; stops if any component differs by 0.01 deaths or more |
| 12 | `12_trend_model.R` | hierarchical negative binomial trend models (glmmTMB), with validation fits ending in 2010, 2013 and 2016 |
| 13 | `13_rates_joinpoint.py` | age-standardised rates and joinpoint trends |
| 14 | `14_population_projections.py` | population projections to 2040 |
| 15–16 | `15_projections.py`, `16_bapc.R` | projection models, rolling-origin evaluation and projections to 2040; Bayesian age-period-cohort models (BAPC/INLA) |
| 17 | `17_secondary.py`, `17b`–`17h` | secondary and sensitivity analyses; analyses by code and subcode; forecast checks; comparisons between definitions; registry comparisons for England and Belgium; paired rate contrasts, code composition and anatomically matched outcomes; bridge-coding transitions |
| 18 | `18_figures.py` | figures |

### Outputs

The pipeline writes tables to `output/tables/`, model objects to `output/models/`, figures to `output/figures/` and the software versions used to `output/software_versions.txt`. The main tables are:

| Table | Content |
|---|---|
| `asr_by_period_setL.csv` | age-standardised rates by period, primary country set (including 2017–2019, the end period of sensitivity analysis S3) |
| `comparison_country_ranks.csv`, `comparison_rank_summary.csv`, `comparison_trend_direction.csv` | country ranks and trends on malignant and combined CNS tumour codes |
| `revision_paired_contrasts.csv`, `revision_country_comparisons_2017_19.csv`, `revision_code_composition.csv` | paired absolute rate contrasts, ranks for 2017–2019 and age-standardised code composition |
| `revision_matched_outcomes.csv`, `revision_matched_decomposition.csv` | anatomically matched outcomes in countries coding at four characters |
| `bridge_coding_*.csv` | ONS dual-coding transitions between code groups, England and Wales |
| `decomp_primary.csv`, `decomp_primary_bootstrap.csv` | primary decomposition |
| `coding_evidence_*.csv` | rate components by code, subcode, age group and baseline; descriptive summaries of inverse changes |
| `trend_*.csv` | trend models and out-of-sample evaluation |
| `projections_aggregate.csv`, `projections_country.csv`, `backtest_*.csv` | projections to 2040 and projection backtests |
| `registry_england_*.csv`, `registry_belgium_*.csv` | registry comparisons (`registry_england_matched.csv`: deaths of residents of England against registrations, 2013–2017) |

### Reproducibility notes

- Random seeds are fixed in `scripts/config.py` and in the R scripts. Python and BLAS are run single-threaded (`run_all.sh`).
- Simulated prediction intervals (step 15) are percentiles of 1,000 draws. Their bounds depend on the NumPy release: with NumPy 2.2.6 instead of 2.5.3, the 10-year coverage of the constant-rate model for malignant deaths was 71% instead of 67%, because in two of 42 evaluations the observed count equalled the simulated lower bound. Point predictions do not change. `requirements.txt` therefore pins the versions used.
- The R model fits are not bitwise reproducible between runs. Estimates from the glmmTMB trend models (step 12) differ from run to run in about the sixth significant digit, and the BAPC/INLA predictions (step 16) by a median of about one part in a million and at most about 0.5% in strata with few deaths. In a full re-run from the source files with the pinned Python packages, all numbers in the main text of the paper were reproduced exactly; some simulated interval bounds and one summary of the Bayesian age-period-cohort backtest in the appendix differed in the last digit.
- The analysis departs from the protocol in the respects listed in `protocol/deviations_published.csv`; entries 24–29 were added in version 1.2.0.

## Version history

- 1.2.1 (18 December 2026): corrected the reference year in the note for Germany in `data/raw/metadata/additional_coding_changes.csv` (Eckert 2019 reports 2017, not 2019) and updated its checksum. The note is not used by any script; outputs are unchanged.
- 1.2.0 (16 December 2026): new study title; paired contrasts of rate changes and ranks for 2017–2019 (`17g_revision_analyses.py`); anatomically matched outcomes (panel groups `C71` and `D33_012`); age-standardised code composition; registry comparison with deaths of residents of England (ONS Nomis); bridge-coding transitions from the ONS dual-coding datasets (`17h_bridge_coding.py`); sensitivity analysis S12 with current ONS mid-year estimates for the UK; audit of the allocation of suppressed German deaths; figures renumbered (`fig1_comparisons`, `fig2_overview`, `fig3_code_groups`). Existing outputs are unchanged.

## Licence

Code: MIT licence (`LICENSE`). The source data remain subject to the terms of their publishers (see `data/README.md`).

## Citation

Please cite the study and this repository; `CITATION.cff` contains the repository metadata. The protocol can be cited as: Lawson McLean A. Demographic change, death certification and recorded mortality from central nervous system tumours in Europe: study protocol for a decomposition of change since 2003 and projections to 2040. Version 1.0. Zenodo, 2026. doi:10.5281/zenodo.23797629.
