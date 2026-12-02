# Subjective Sleepiness and Resting-State EEG Theta/Alpha Ratio

**BMEN 600 – Group 6 (The Walkers):** Alex Mayhew, Gem Lascano, Krina Liaridis, Shawna Bilodeau
University of Calgary, Department of Biomedical Engineering · Dr. Farago and Dr. Park · Fall 2026

## Research question

Is the resting-state EEG theta/alpha (T/A) power ratio associated with **within-person changes in state sleepiness** (Karolinska Sleepiness Scale, KSS), **between-person differences in trait sleepiness** (Epworth Sleepiness Scale, ESS), or both?

- **Primary outcome:** log10 T/A ratio (secondary: log10 theta power, log10 alpha power)
- **State:** repeated-measures correlation, KSS vs EEG within participants (compared with a pooled Pearson correlation)
- **Trait:** Spearman correlation, ESS vs each participant's mean EEG; Mann–Whitney U for ESS ≤ 10 vs > 10
- **Supplementary:** linear mixed-effects models; sensitivity analysis without one EEG outlier (sub-59)
- Bonferroni correction across the 3 EEG measures: α = 0.05 / 3 = 0.017

## Dataset

- **Source:** OpenNeuro **ds004148**, version 1.0.1 – *A test-retest resting and cognitive state EEG dataset*
  https://openneuro.org/datasets/ds004148/versions/1.0.1 · DOI: 10.18112/openneuro.ds004148.v1.0.1
- **Paper:** Y. Wang et al., *Scientific Data*, vol. 9, p. 566, 2022. https://doi.org/10.1038/s41597-022-01607-9
- **Licence:** CC0 1.0 (public domain, de-identified). Raw EEG files are **not** copied into this repository because of their size (~13 GB for the eyes-closed files); they stay on OpenNeuro.
- **Used here:** the dataset authors' preprocessed **eyes-closed** recordings
  `derivatives/preprocessed data/preprocessed_data/subXX_0Y_EC.set` (61 channels, 500 Hz, 5 min), plus KSS, ESS, age and sex from `participants.tsv`.
- **Sample:** 60 students × 3 sessions (Session 2 = +90 min, Session 3 = +1 month). 4 participants with missing KSS were excluded → **56 participants, 168 recordings**. The independent case is the participant.

### How to access the data

You do **not** need to download anything to reproduce the statistics: the extracted feature tables are in this repository (`raw_data/sleepiness_eeg_dataset.csv`, `clean_data/sleepiness_eeg_clean.csv`).
To rebuild the features from the raw EEG, run `raw_data/consolidate_raw_data.ipynb` in Google Colab; it downloads each eyes-closed `.set` file from OpenNeuro automatically (takes ~30–60 min).

## Repository map

```
├── README.md
├── data_cleaning.py                     # Step 2: removes participants with missing KSS
├── raw_data/
│   ├── consolidate_raw_data.ipynb       # Step 1: download EEG, compute theta/alpha/T/A, merge questionnaires
│   └── sleepiness_eeg_dataset.csv       # 60 participants × 3 sessions (180 rows)
├── clean_data/
│   ├── sleepiness_eeg_clean.csv         # 56 participants × 3 sessions (168 rows) – used by all analyses
│   └── kss_vs_ratio_change.png.png      # Figure 1 of the report
├── processed_data/
│   └── TA_KSS_FIG1.ipynb                # Step 3: makes Figure 1 (within-person KSS vs T/A)
└── analysis/
    ├── final_analysis_group6.R          # Step 4: all statistics, tables and remaining figures
    ├── 1a_ … 7_ *.csv                   # 8 result tables (outputs of the R script)
    └── figA_ … figE_ *.png              # 5 figures (outputs of the R script)
```

**Columns in `sleepiness_eeg_clean.csv`:** `participant_id, session, age, sex, KSS, ARSQ_sleepiness, ESS_avg, theta, alpha, theta_alpha_ratio, log_theta, log_alpha` (theta/alpha in µV²/Hz, averaged over 61 channels; ARSQ is not analysed).

## Software and setup

| Step | Platform | Packages |
|---|---|---|
| Feature extraction, cleaning, Figure 1 | Python 3 (Google Colab) | numpy, pandas, scipy (`scipy.io.loadmat`, `scipy.signal.welch`), matplotlib, mne |
| Statistics, tables, Figures 2–3 | R 4.6.2 (RStudio) | lme4, lmerTest, rmcorr, base R graphics |

- **Colab:** open a notebook from GitHub (File → Open notebook → GitHub tab) and run all cells. Colab already includes numpy, pandas, scipy and matplotlib; the notebook installs `mne` itself.
- **R:** the script installs `lme4`, `lmerTest` and `rmcorr` automatically if they are missing.

## How to run the analysis

1. **Feature extraction (optional – output already in repo):** run `raw_data/consolidate_raw_data.ipynb` in Colab → `raw_data/sleepiness_eeg_dataset.csv`.
   Welch PSD per channel (4-s Hann windows, 50% overlap); theta = 4–<8 Hz, alpha = 8–<13 Hz, averaged across all 61 channels; T/A = theta / alpha.
2. **Cleaning:** from the repository root, run
   ```
   python data_cleaning.py
   ```
   → `clean_data/sleepiness_eeg_clean.csv` (removes sub-21, sub-28, sub-43, sub-60; checks 3 complete sessions per person).
3. **Figure 1:** run `processed_data/TA_KSS_FIG1.ipynb` in Colab → `kss_vs_ratio_change.png`.
4. **Statistics:** open `analysis/final_analysis_group6.R` in RStudio and run the whole script (Code → Run Region → Run All; Ctrl+Alt+R / Cmd+Option+R).
   It uses `sleepiness_eeg_clean.csv` from the working folder if present, otherwise downloads it from this repository. Results are written to a `final_results/` folder in your working directory (the copies committed here are in `analysis/`).

## Expected outputs (what makes each result in the report)

| Report item | Made by | File |
|---|---|---|
| Sample and data-quality checks (Section 4.1) | `final_analysis_group6.R` step 1 | `1a_sample_and_data_quality.csv` |
| Table 2 – KSS and EEG by session | step 1 | `1b_descriptives_by_session.csv` |
| **Primary result** – state repeated-measures correlation (Section 4.2, Table 3) | step 2 | `2_state_rmcorr.csv` |
| Trait Spearman correlation (Section 4.3, Table 3) | step 3 | `3_trait_spearman.csv` |
| ESS ≤ 10 vs > 10 Mann–Whitney (Table 3) | step 4 | `4_group_mannwhitney.csv` |
| Mixed-effects models (Section 4.4) | step 5 | `5_mixed_models.csv` |
| Pooled Pearson vs repeated-measures comparison (Section 4.5, Table 3) | step 6 | `6_pooled_vs_rmcorr.csv` |
| Sensitivity without sub-59 (Section 4.5) | step 7 | `7_sensitivity_without_outlier.csv` |
| **Figure 1** – within-person KSS vs T/A | `TA_KSS_FIG1.ipynb` | `clean_data/kss_vs_ratio_change.png.png` |
| **Figure 2** – ESS vs mean T/A | R script step 8 | `figB_trait_ESS_vs_TA.png` |
| **Figure 3** – mixed-model forest plot | R script step 8 | `figD_mixed_model_forest.png` |
| Extra figures (not in report) | R script step 8 | `figA_sessions_spaghetti.png`, `figC_ESS_groups.png`, `figE_state_within_person.png` |

## Key results

- **State:** T/A ratio rose with KSS within participants (repeated-measures r = 0.29, 95% CI 0.11–0.45, p = 0.002), about 10% per KSS point, driven mainly by lower alpha power (r = −0.25, p = 0.007).
- **Trait:** no significant association with ESS (Spearman ρ = 0.06, 95% CI −0.23 to 0.35, p = 0.66).

## AI-assisted work

ChatGPT and Claude were used for literature searching, analysis planning, code writing and debugging, figure generation and editing text. All numbers come from the scripts above; the team ran the code end to end, checked every value against the output CSVs, and checked every reference against its DOI.

## Project history

The team first considered the Calgary Preschool MRI dataset and OpenNeuro ds005505, then chose ds004148 because it has repeated EEG sessions with state and trait sleepiness measures.
Midterm plan: [TEAM 6 MIDTERM PROJECT PLAN.pdf](https://github.com/user-attachments/files/32979503/TEAM.6.MIDTERM.PROJECT.PLAN.pdf)
