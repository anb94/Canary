#!/usr/bin/env python3
"""Unit tests for Tutorial-for-Phenotype-File.py helper functions."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd


def _load_tutorial():
    path = Path(__file__).resolve().parent.parent / "Tutorial-for-Phenotype-File.py"
    spec = importlib.util.spec_from_file_location("canary_pheno_tutorial", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    tut = _load_tutorial()

    # 1. Baseline BMI/WHR uses earliest visit (F80DAYS), not post-diagnosis mean
    form80 = pd.DataFrame({
        "dbGaP_Subject_ID": [101, 101, 102],
        "F80DAYS": [365, 0, 10],
        "BMIX": [19.0, 27.5, 24.0],
        "WHRX": [0.75, 0.85, 0.80],
    })
    base80 = tut.extract_baseline_anthropometrics(form80).set_index("dbGaP_Subject_ID")
    assert base80.loc[101, "BASELINE_BMI"] == 27.5, "Must use baseline (day 0) BMI, not post-diagnosis visit or mean"
    assert base80.loc[101, "BASELINE_WHR"] == 0.85

    # 2. Multi-row forms aggregate before joining; controls require follow-up
    form2 = pd.DataFrame({
        "dbGaP_Subject_ID": [101, 102, 103],
        "AGE": [60, 62, 65],
        "RACE": [5, 3, np.nan],
        "DIAB": [0, 1, 0],
    })
    form30 = pd.DataFrame({
        "dbGaP_Subject_ID": [101, 101, 102],
        "PANCREAT": [0, 1, 0],
    })
    form41 = pd.DataFrame({
        "dbGaP_Subject_ID": [101, 102],
        "SPANISH": [0, 0],
        "BLACK": [0, 1],
    })
    # Subject 103 has no adjudicated outcome follow-up row in outc_ct_os
    outc_ct_os = pd.DataFrame({
        "dbGaP_Subject_ID": [101, 102, 102],
        "PANCREASDY": [730.5, np.nan, np.nan],
        "DEATH": [1, 0, 0],
        "DEATHDY": [1095.75, np.nan, np.nan],
        "ENDWHIDY": [1095.75, 500.0, 1200.0],
        "ENDFOLLOWDY": [1095.75, 500.0, 1200.0],
    })
    outc_cancer = pd.DataFrame({
        "dbGaP_Subject_ID": [101],
        "PANCREAS": [1.0],
        "ICDCODE": ["C25"],
        "BEHAVIOR": [3],
        "DIAGSTAT": [1],
        "LATERAL": [0],
        "MRPHHISTB": [8140],
        "GRADING": [2],
        "SIZE": [30],
        "STAGE": [4],
    })

    pheno_tbl = tut.build_phenotype_table(form2, form30, form41, form80, outc_ct_os, outc_cancer)
    assert len(pheno_tbl) == 3
    p_idx = pheno_tbl.set_index("dbGaP_Subject_ID")
    assert p_idx.loc[101, "PANCREATITIS"] == 1, "Later-row pancreatitis must not be lost by drop_duplicates"
    assert bool(p_idx.loc[103, "has_followup"]) is False

    # Join to 4 genotype samples (S4 is unmatched)
    geno = pd.DataFrame({
        "FID": ["S1", "S2", "S3", "S4"],
        "IID": ["S1", "S2", "S3", "S4"],
        "In-Fam-ID-Dad": [0, 0, 0, 0],
        "In-Fam-ID-Mum": [0, 0, 0, 0],
        "dbGaP_Subject_ID": [101, 102, 103, np.nan],
    })
    merged = pd.merge(geno, pheno_tbl, how="left", on="dbGaP_Subject_ID")

    pfam = tut.controls_for_matched_subjects(merged)
    pfam_tsv = pfam.to_csv(sep="\t", index=False, header=False)
    expected_pfam = (
        "S1\tS1\t0\t0\t2\t2\n"   # matched case
        "S2\tS2\t0\t0\t2\t1\n"   # matched control with follow-up
        "S3\tS3\t0\t0\t2\t-9\n"  # matched subject without outcome follow-up -> missing case
        "S4\tS4\t0\t0\t0\t-9\n"  # unmatched sample -> sex=0, case=-9
    )
    assert pfam_tsv == expected_pfam, f"Unexpected pfam:\n{pfam_tsv}"

    # 3. Covariate table excludes post-outcome colliders, dummy-encodes race, deduplicates PCs, keeps NaN for NA export
    phenogeno = pd.DataFrame({
        "SAMPLE_ID": ["S1", "S1", "S2", "S3"],
        "PC1": [0.01, 0.99, 0.02, 0.03],
        "PC2": [0.04, 0.99, 0.05, 0.06],
        "PC3": [0.07, 0.99, 0.08, 0.09],
    })
    covar = tut.build_covariate_table(merged, phenogeno, study_name="GARNET")
    assert len(covar) == 4, "Duplicate SAMPLE_ID in phenogeno must not multiply rows"
    assert "PAN_CAN_MONTHS_SURVIVED" not in covar.columns
    assert "DECEASED" not in covar.columns
    assert "race" not in covar.columns, "Nominal race must be dummy-encoded, not raw integer"
    assert "race_5" in covar.columns
    assert "STUDY" in covar.columns and (covar["STUDY"] == "GARNET").all()
    assert pd.isna(covar.loc[covar["IID"] == "S3", "race_5"].iloc[0]), "Missing race must stay NA"
    covar_csv = covar.to_csv(sep="\t", index=False, na_rep="NA")
    assert "-9" not in covar_csv, "Covariate file must use NA rather than -9"

    # 4. Separate survival table contains only cases
    surv = tut.build_survival_table(merged)
    assert list(surv["IID"]) == ["S1"]
    assert abs(surv["PAN_CAN_MONTHS_SURVIVED"].iloc[0] - 12.0) < 1e-6

    print("PASS  all Tutorial-for-Phenotype-File.py unit tests passed")


if __name__ == "__main__":
    main()
