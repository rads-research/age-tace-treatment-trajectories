# Age-related differences in longitudinal treatment trajectories following transarterial chemoembolization for hepatocellular carcinoma

Analysis code and aggregate results for the manuscript of the same title.

No patient-level data are stored in this repository. The analyses use three publicly available, de-identified datasets, which must be obtained from the original repositories.

## Source data

| Cohort (manuscript name) | Dataset | Identifier | License |
|---|---|---|---|
| WAW-TACE-2 | WAW-TACE-2, version 2 | doi:10.5281/zenodo.24542854 | CC BY-NC 4.0 |
| WAW-TACE | WAW-TACE, version 2 | doi:10.5281/zenodo.12741586 | CC BY 4.0 |
| TCIA | HCC-TACE-Seg, The Cancer Imaging Archive | doi:10.7937/TCIA.5FNA-0924 | CC BY 4.0 |

`results/source_manifest.csv` lists the source files used, with SHA-256 checksums and file sizes.

## Contents

| Path | Description |
|---|---|
| `notebooks/01_primary_analysis.ipynb` | Data harmonization, cohort description, treatment-record checks, cumulative repeat TACE analysis, competing-risk estimates, survival, and prognostic discrimination |
| `notebooks/02_sensitivity_and_survival_analysis.ipynb` | Timing windows, covariate-dependent censoring, spline analysis, cause-specific regression, cohort-specific survival models, and restricted mean survival time contrasts |
| `scripts/transplant_free_rate.py` | Poisson regression of repeat TACE per transplant-free person-time, with dispersion statistics |
| `scripts/baseline_and_followup.py` | Baseline characteristics of WAW-TACE-2 by age group and reverse Kaplan–Meier median follow-up |
| `scripts/draw_figures.py` | Figs 1–4, S1 Fig, and S2 Fig |
| `scripts/transplant_status_completeness.py` | Horizon-specific transplant event-status completeness |
| `results/` | Aggregate outputs reported in the manuscript and supporting information |

## Results files

| File | Reported in |
|---|---|
| `baseline_cohorts.csv` | Table 1 |
| `baseline_by_age.csv` | S1 Table E |
| `reverse_KM_followup.csv` | Median potential follow-up (Results; S1 Table E) |
| `*_harmonized_missing.csv` | S1 Table A |
| `source_discrepancies.csv` | S1 Table B |
| `imaging_coverage.csv` | S1 Table C |
| `*_total_TACE_descriptive.csv` | S1 Table D |
| `unadjusted_repeat_counts.csv`, `unadjusted_age_contrast.csv` | Fig 1; S2 Table C |
| `adjusted_repeat_counts.csv` | Table 2; Fig 2; S2 Table A |
| `timing_adjusted.csv`, `conditional_censor.csv` | Table 2; Fig 2; S2 Table B |
| `age_spline.csv` | S2 Fig; S2 Table D |
| `transplant_free_rate.csv` | Table 2; S2 Table E; dispersion statistics (Results) |
| `competing_risk_summary.csv` | Fig 3; S3 Table A |
| `adjusted_cause_specific.csv` | S3 Table B |
| `transplant_status_completeness.csv` | S3 Table C |
| `survival_RMST.csv`, `RMST_contrasts.csv` | Fig 4; Table 3; S4 Table A and B |
| `survival_associations.csv` | Table 3; S4 Table C |
| `PH_*.csv` | S4 Table D |
| `prognostic_summary.csv`, `apparent_internal_calibration.csv`, `conditional_frozen_discrimination.csv` | S5 Table |

The event-status completeness table (S3 Table C) is produced by `scripts/transplant_status_completeness.py`.

## Requirements

Python 3.13.18 with pandas 2.2.3, NumPy 2.4.6, and lifelines 0.30.3. The notebooks also use patsy, matplotlib, openpyxl, and requests; additional packages for the scripts are listed in `scripts/requirements.txt`. The figure script uses the Tinos and Liberation Sans fonts; other fonts may change the rendering.

## Running the analysis

1. Download the source clinical files listed in `results/source_manifest.csv` from the repositories above and place them in a folder named `raw` inside the project folder. The notebooks download the Zenodo files automatically if they are absent; the TCIA clinical spreadsheet must be added manually.
2. Run `notebooks/01_primary_analysis.ipynb`, then `notebooks/02_sensitivity_and_survival_analysis.ipynb`, from the project folder. Each run writes its outputs, including the harmonized cohort files, to a new run folder.
3. Run the scripts, where `HARMONIZED_DIR` is the run folder containing the harmonized cohort files, `RESULTS_DIR` contains the aggregate result files, and `DATA_DIR` contains `clinical_data_wawtace2.csv` and `follow_up_wawtace2.zip`:

```
python scripts/baseline_and_followup.py --harmonized-dir HARMONIZED_DIR --output-dir RESULTS_DIR
python scripts/transplant_free_rate.py --data-dir DATA_DIR --output RESULTS_DIR/transplant_free_rate.csv
python scripts/draw_figures.py --harmonized-dir HARMONIZED_DIR --results-dir RESULTS_DIR --data-dir DATA_DIR --output-dir FIGURES_DIR
```

`scripts/transplant_status_completeness.py` is run from the folder containing `clinical_data_wawtace2.csv` and `follow_up_wawtace2.zip`.

Bootstrap confidence intervals use 1,000 patient-level resamples.
