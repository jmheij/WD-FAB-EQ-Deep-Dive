# Informing Dimension-Specific Modules for the Mobility and Anxiety/Depression Dimensions of the EQ-5D-5L Using Calibrated Item Banks

This repository contains the R code for the analyses in the paper. The EQ-5D-5L mobility (MO) and anxiety/depression (AD) items are analyzed together with the Basic Mobility and Mood & Emotions item banks of the Work Disability Functional Assessment Battery (WD-FAB). The code saves the results behind the tables and text as plain CSV files with unrounded numbers.

Citation: pending

## Data

The data are not included, so the scripts cannot be run without access to them. They come from the German validation and calibration survey of the WD-FAB among applicants for a disability pension (N = 1,363) and belong to the German Pension Assurance (Deutsche Rentenversicherung Bund). They are not publicly available and cannot be archived outside the institution. Requests to discuss access can be sent to You-Shan Feng (University of Tübingen).

## Files

| File | Content |
|---|---|
| `0_prepare_data.R` | Settings, data, and item sets. Sourced by the other two scripts |
| `1_irt_cat.R` | Sample description, graded response models, post hoc computerized adaptive testing (CAT) simulations, and bifactor models |
| `2_dif.R` | Differential item functioning (DIF) of MO and AD |
| `items.csv` | The 59 Basic Mobility and 36 Mood & Emotions items: variable name, bank, anchor item (TRUE/FALSE), questionnaire form (anchor, a, b, c, or "a, c" for items given in both), response format, and short label (not the item wording) |

## How to run

Set `data_file` and `out_dir` at the top of `0_prepare_data.R` (the default paths point outside this folder). Then run the scripts from this folder (about 10 minutes each):

```
Rscript 1_irt_cat.R
Rscript 2_dif.R
```

The code was run in R 4.4.2 with mirt 1.45.1, mirtCAT 1.14, GPArotation 2025.3.1, haven 2.5.5, and tidyselect 1.2.1. Other versions may give slightly different estimates.

## Results

| File | Content | Reported in |
|---|---|---|
| `sample_counts.csv`, `sample_means.csv` | Sample characteristics (an empty `level` means missing) | Table 1, text |
| `item_parameters.csv` | Slope (a), thresholds (b1 to b5), standard errors, standardized loading, infit, and outfit | Tables 2, S1, S2, and S4, Figures 1 and S1 |
| `item_information.csv` | Mean information of each item by theta range, and its rank (1 = most informative) | Tables 2 and S4 |
| `theta_distribution.csv` | Number of participants by theta range | Text |
| `theta_by_level.csv` | Theta from the bank items only, by EQ-5D-5L response level, for participants who answered a form and those who answered only the anchor items | Figure 2, text |
| `item_fit.csv`, `model_fit.csv` | S-X2 and C2 by questionnaire form | Table S3 |
| `bifactor_parameters.csv`, `bifactor_information.csv` | Bifactor model: specific factor of each item, parameters on the general factor, and information | Table S4 |
| `cat_fixed_length.csv`, `cat_se_rule.csv`, `cat_stop_rules.csv` | CAT with one to five bank items after the EQ-5D-5L item, CAT until SE < 0.3, and variants in which respondents at level 1 (or 1 and 2) stop after the EQ-5D-5L item. `mad` is the mean absolute difference from the theta based on all answered bank items | Table S5, Figure 3 |
| `dif_main.csv`, `dif_checks.csv` | DIF tests, effect sizes, and item parameters by group | Tables S6 and S7, Figure S2 |
| `sessionInfo.txt` | R and package versions of the run | |

## Variables

| Variable | Content and coding |
|---|---|
| `questoinnaire_code` | Questionnaire version, 1-36 (spelled as in the data) |
| `Z_EQ5D_1` to `Z_EQ5D_5` | EQ-5D-5L mobility, self-care, usual activities, pain/discomfort, and anxiety/depression, from 1 (no problems) to 5 (unable or extreme problems) |
| `Z_EQVAS_n` | EQ VAS, 0-100 |
| `Z_SRH` | Self-rated health: 1 excellent, 2 very good, 3 good, 4 fair, 5 poor |
| `Z_SEX` | 1 women, 2 men, 3 diverse (DIF: 1 and 3 vs 2) |
| `Z_ALTER` | Age in years |
| `Z_SCHULAB` | Highest school qualification: 1 none, 2 Hauptschule, 3 Realschule/POL, 4 Fachhochschulreife, 5 Abitur, 6 other (DIF: 1-3 vs 4-5) |
| `Z_GRUND_RENTE` | Medical reason for the pension application: 1 musculoskeletal, 2 psychiatric, 3 internal organs, 4 other (DIF: 1 and 3 vs 2) |
| `Z_GEHHILFE` | Uses a walking aid: 1 yes, 2 no (asked of participants who received a Basic Mobility form) |

Bank items are coded so that higher responses indicate more limitation or more mood problems. Most have five levels, and PD458 has six. Basic Mobility items that also have a version for walking-aid users are used in their standard version. Suffixes in the item names:

- `_r`: reverse-coded agreement item (the agreement items II139 and II164 did not need reverse coding)
- `_1`: item with separate parameters by group in the US calibration because of DIF
- `_comb`: item given in two German wordings, combined into one variable

## Funding

This study was funded by the EuroQol Research Foundation (grant 2200-RA). The views expressed are those of the authors and do not necessarily reflect those of the EuroQol Research Foundation.

