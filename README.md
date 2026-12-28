# METS-VF-NAFLD

Statistical analysis code for the association between the metabolic score for visceral fat (METS-VF) and nonalcoholic fatty liver disease (NAFLD) in a Chinese longitudinal cohort and two US National Health and Nutrition Examination Survey (NHANES) samples.

## How to run

Run the commands from the repository root. The NHANES analysis runs independently of the Chinese cohort.

```sh
Rscript --vanilla R/analysis.R nhanes
Rscript --vanilla R/analysis.R cohort
Rscript --vanilla R/analysis.R sensitivity
```

Use `Rscript --vanilla R/analysis.R all` to run all three analyses. R calls Python automatically. The defaults are `data/` for inputs, `results/` for outputs and `python` for the interpreter. Set `METS_DATA`, `METS_RESULTS` or `PYTHON` to override them.

## Software

The study used R 4.4.1 and 4.4.3 and Python 3.12. For the spline analyses, use R 4.4.3 with survival 3.8-3 and survey 4.5. The original interval-censoring and censoring-weight analyses used R 4.4.1 with survival 3.6-4.

The full set of scripts can be run with R 4.4.3 (survival 3.8-3, survey 4.5, foreign 0.8-88) and Python 3.12 (NumPy 2.3.5, pandas 3.0.1). The sensitivity analysis can also be run separately under R 4.4.1. Random seeds are set in the scripts. Preserve input row order for bootstrap analyses.

## Data

### NHANES

Download the public XPT files from the [National Center for Health Statistics](https://wwwn.cdc.gov/nchs/nhanes/). Keep each period in a separate folder and use the following file names, replacing `<module>` with each module code.

| Survey period | File pattern |
| --- | --- |
| 2017–March 2020, pre-pandemic | `data/nhanes/2017_2020/P_<module>.xpt` |
| August 2021–August 2023 | `data/nhanes/2021_2023/<module>_L.xpt` |

Modules for each period are `DEMO`, `BMX`, `LUX`, `GLU`, `TRIGLY`, `HDL`, `ALQ`, `HEPBD`, `HEPC`, `MCQ`, `RXQ_RX`, `BIOPRO`, `BPXO`, `TCHOL` and `GHB`. The script links files within each period, applies eligibility criteria and uses fasting subsample weights, strata and primary sampling units.

### Chinese cohort

Individual-level cohort data are restricted and are not distributed here. The cohort analysis starts from the eligible study population. Use one row per participant in `data/cohort.csv`, with numeric columns and no personal identifiers. Supply unrounded baseline scores calculated as described in Section 2.4 of the manuscript.

| Columns | Units or coding |
| --- | --- |
| `METS_VF`, `VAI`, `WHtR` | Baseline indices |
| `age`, `sex` | Years, 1 for men and 0 for women |
| `Height`, `WEIGHT`, `BMI`, `WC` | cm, kg, kg/m², cm |
| `FPG`, `TG`, `HDL_C`, `TC`, `LDL_C` | mmol/L |
| `HbA1c`, `ALT`, `AST`, `UA` | %, U/L, U/L, µmol/L |
| `SBP`, `DBP` | mmHg |
| `outcome`, `followup_days` | 1 for incident NAFLD and 0 for censoring, days from baseline to first positive or last negative ultrasound |

For `sensitivity`, include the following additional columns.

- `lastneg` gives days from baseline to the last negative ultrasound. Use 0 for a baseline lower bound and `followup_days` for censored observations.
- `entry_days` gives the baseline day relative to a common calendar origin for all participants.
- `event_BMI`, `event_WC`, `event_FPG`, `event_HbA1c`, `event_SBP`, `event_DBP`, `event_TG` and `event_HDL_C` give measurements at the first positive ultrasound in the same units as at baseline. Leave these fields empty for censored observations.

For Table S11, we excluded participants with NAFLD first detected within 365.25 days of baseline (`outcome == 1` and `followup_days <= 365.25`). This is the same one-year cutoff used in Table 4.

## Outputs

The scripts write CSV files with numerical estimates and curve coordinates. Table and figure labels follow the manuscript and supplement.

| Analysis | Main outputs |
| --- | --- |
| `cohort` | Tables 1–4, Tables S1, S2, S8–S10, Figures 2–6 and Figure S1 |
| `sensitivity` | Reduced adjustment models and Tables S6, S7, S11 and S12 |
| `nhanes` | Tables 5–8, Tables S3–S5 and Figures 7–8 |

The Table 1 summary reports height in metres. Figure 6 uses `calibration12_points.csv` and `calibration12_curves.csv`. The NHANES regression estimates for Tables 6, 7 and S4 are combined by period in `T6_T7_S4_*.csv`. The `item` column identifies each table.
