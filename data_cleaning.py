"""Cleaning step for the sleepiness-EEG project (BMEN 600, Group 6).

Input : raw_data/sleepiness_eeg_dataset.csv  (60 participants x 3 sessions = 180 rows,
        made by raw_data/consolidate_raw_data.ipynb)
Output: clean_data/sleepiness_eeg_clean.csv  (56 participants x 3 sessions = 168 rows)

Rule: complete-case analysis. Any participant with a missing KSS rating in any
session is removed entirely (sub-21, sub-28, sub-43, sub-60).
The log10 theta and log10 alpha columns are already created by the
consolidation notebook, so no new columns are added here.

Run from the repository root:  python data_cleaning.py
"""
import pandas as pd

RAW = "raw_data/sleepiness_eeg_dataset.csv"
CLEAN = "clean_data/sleepiness_eeg_clean.csv"

df = pd.read_csv(RAW)
missing_kss = sorted(df.loc[df["KSS"].isna(), "participant_id"].unique())
clean = df[~df["participant_id"].isin(missing_kss)].reset_index(drop=True)

print(f"Excluded (missing KSS): {missing_kss}")
print(f"Rows: {len(df)} -> {len(clean)}; participants: "
      f"{df['participant_id'].nunique()} -> {clean['participant_id'].nunique()}")

# quality checks
assert clean.groupby("participant_id").size().eq(3).all(), "each participant should have 3 sessions"
assert clean[["KSS", "ESS_avg", "theta", "alpha"]].notna().all().all(), "no missing KSS/ESS/EEG values"

clean.to_csv(CLEAN, index=False)
print(f"Saved {CLEAN}")
