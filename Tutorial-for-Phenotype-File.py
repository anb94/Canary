import os
import numpy as np
import pandas as pd

pd.set_option('display.max_columns', 120)


##################################################
# WHI walkthrough for the phenotype, covariate, and .pfam files used by Canary.
# Copy this file and edit the paths and dbGaP filenames in main() for your study.
#
# For a convert prefix and directory named GARNET, this writes:
#   GARNET_pheno.tsv    (FID, IID, case; PLINK codes: 1 = control, 2 = case, -9 = missing)
#   GARNET_covar.tsv    (case-control GWAS covariates, NA for missing, no post-outcome colliders)
#   GARNET_survival.tsv (optional case-only survival fields, kept separate from GWAS covariates)
#   GARNET_allchr.pfam  (updated with integer sex and case)
#
# Important epidemiological / GWAS notes:
# 1. Never adjust a case-control GWAS for post-diagnosis outcomes (such as survival
#    time or death status): doing so causes collider bias and drops all controls.
# 2. Use baseline (enrollment) BMI and WHR rather than averaging across all visits,
#    because pancreatic cancer causes severe post-diagnosis weight loss (cachexia).
# 3. For baseline comorbidities (diabetes, pancreatitis), ensure you use pre-diagnosis
#    / baseline records only (new-onset diabetes can be an early cancer symptom).
# 4. Nominal categorical race codes (1..8) must be dummy-encoded (or analyses stratified
#    by genetic ancestry) rather than entered as a single linear numeric covariate.
# 5. For merged cohorts, recompute 10-20 PCs on the merged QC'd genotypes with
#    `plink2 --pca` and adjust for sub-study/array (`STUDY`) rather than relying only
#    on 3 pre-computed sub-study PCs.
##################################################


def drop_duplicate_samples(samples):
    """Keep one row per known SAMPLE_ID; preserve unmatched (NaN) rows."""
    known = samples['SAMPLE_ID'].notna()
    return pd.concat(
        [
            samples.loc[known].drop_duplicates(subset=['SAMPLE_ID']),
            samples.loc[~known],
        ],
        ignore_index=True,
    )


def extract_baseline_anthropometrics(form80):
    """Select baseline (earliest visit) BMI and WHR per subject to avoid post-diagnosis cachexia bias."""
    df = form80.copy()
    if 'F80DAYS' in df.columns:
        df = df.sort_values(['dbGaP_Subject_ID', 'F80DAYS'], na_position='last')
    baseline = df.drop_duplicates(subset=['dbGaP_Subject_ID'], keep='first')
    return baseline[['dbGaP_Subject_ID', 'BMIX', 'WHRX']].rename(
        columns={'BMIX': 'BASELINE_BMI', 'WHRX': 'BASELINE_WHR'}
    )


def build_phenotype_table(form2, form30, form41, form80, outc_ct_os, outc_cancer_rel4):
    """Aggregate each WHI form to one row per subject before joining into my_pheno_file."""
    # Form 2 (enrollment baseline): age, race, baseline diabetes
    f2 = form2[['dbGaP_Subject_ID', 'AGE', 'RACE', 'DIAB']].drop_duplicates(
        subset=['dbGaP_Subject_ID'], keep='first'
    )

    # Multi-row forms: aggregate per subject BEFORE merging so later visits aren't dropped arbitrarily.
    f41 = form41.groupby('dbGaP_Subject_ID', as_index=False)[['SPANISH', 'BLACK']].max()
    f30 = form30.groupby('dbGaP_Subject_ID', as_index=False)[['PANCREAT']].max()

    # Adjudicated outcome follow-up (keep latest follow-up record per subject)
    ct_os = outc_ct_os[
        ['dbGaP_Subject_ID', 'PANCREASDY', 'DEATH', 'DEATHDY', 'ENDWHIDY', 'ENDFOLLOWDY']
    ].copy()
    if 'ENDFOLLOWDY' in ct_os.columns:
        ct_os = ct_os.sort_values(['dbGaP_Subject_ID', 'ENDFOLLOWDY'], na_position='first')
    ct_os = ct_os.drop_duplicates(subset=['dbGaP_Subject_ID'], keep='last')
    ct_os['has_followup'] = True

    # PANCREAS == 1 is a pancreatic-cancer case. PLINK stores a case as 2.
    pancan_occ = outc_cancer_rel4[outc_cancer_rel4['PANCREAS'] == 1.0].copy()
    pancan_occ['case'] = 2
    pancan_occ = pancan_occ.drop_duplicates(subset=['dbGaP_Subject_ID'], keep='first')

    # Baseline BMI and WHR (pre-diagnosis enrollment visit, not all-visit mean)
    f80_base = extract_baseline_anthropometrics(form80)

    my_pheno = f2.copy()
    my_pheno = pd.merge(my_pheno, f41, how='left', on='dbGaP_Subject_ID')
    my_pheno = pd.merge(my_pheno, f30, how='left', on='dbGaP_Subject_ID')
    my_pheno = pd.merge(my_pheno, ct_os, how='left', on='dbGaP_Subject_ID')
    my_pheno = pd.merge(
        my_pheno,
        pancan_occ[
            [
                'dbGaP_Subject_ID', 'PANCREAS', 'ICDCODE', 'BEHAVIOR', 'DIAGSTAT',
                'LATERAL', 'MRPHHISTB', 'GRADING', 'SIZE', 'STAGE', 'case',
            ]
        ],
        how='left',
        on='dbGaP_Subject_ID',
    )
    my_pheno = pd.merge(my_pheno, f80_base, how='left', on='dbGaP_Subject_ID')
    my_pheno['has_followup'] = my_pheno['has_followup'].fillna(False)

    # WHI participants are women, so sex is 2 for every matched subject.
    # PLINK codes sex as 1 = male, 2 = female, 0 = unknown.
    my_pheno['sex'] = 2

    my_pheno = my_pheno.rename(
        columns={
            'RACE': 'race',
            'DIAB': 'HISTORY_DIABETES',
            'SPANISH': 'SPANISH_RACE',
            'PANCREAT': 'PANCREATITIS',
            'PANCREASDY': 'AGE_DIAGNOSED',
            'DEATH': 'DECEASED',
            'DEATHDY': 'AGE_DEATH',
            'ENDFOLLOWDY': 'AGE_END_FOLLOW',
            'PANCREAS': 'PAN_CAN',
            'ICDCODE': 'PAN_CAN_LOCATION',
            'BEHAVIOR': 'TUMOUR_BEHAVIOUR',
            'DIAGSTAT': 'DIAGNOSIS_STATUS',
            'LATERAL': 'LATERALITY',
            'MRPHHISTB': 'TUMOUR_MORPHOLOGY',
            'GRADING': 'TUMOUR_GRADE',
            'SIZE': 'TUMOUR_SIZE',
            'STAGE': 'TUMOUR_STAGE',
        }
    )

    # Outcome files store days since enrollment; convert days to years (365.25 days/year).
    my_pheno['AGE_DIAGNOSED'] = my_pheno['AGE'] + (my_pheno['AGE_DIAGNOSED'] / 365.25)
    my_pheno['AGE_DEATH'] = my_pheno['AGE'] + (my_pheno['AGE_DEATH'] / 365.25)
    my_pheno['PAN_CAN_MONTHS_SURVIVED'] = (my_pheno['AGE_DEATH'] - my_pheno['AGE_DIAGNOSED']) * 12.0
    my_pheno['AGE_END_FOLLOW'] = my_pheno['AGE'] + (my_pheno['AGE_END_FOLLOW'] / 365.25)

    return my_pheno


def controls_for_matched_subjects(dataset):
    """Build .pfam columns with integer sex and case.

    A matched subject with adjudicated follow-up (has_followup == True) and no
    pancreatic-cancer record is a control (1). Unmatched genotype samples or
    subjects without outcome follow-up stay missing (case = -9; unmatched sex = 0).
    """
    phenotype = dataset[['FID', 'IID', 'In-Fam-ID-Dad', 'In-Fam-ID-Mum', 'sex', 'case']].copy()
    has_followup = (
        dataset['has_followup'].fillna(False).astype(bool)
        if 'has_followup' in dataset.columns
        else dataset['dbGaP_Subject_ID'].notna()
    )
    eligible_control = dataset['dbGaP_Subject_ID'].notna() & has_followup
    phenotype.loc[eligible_control, 'case'] = phenotype.loc[eligible_control, 'case'].fillna(1)
    phenotype['case'] = phenotype['case'].fillna(-9).astype(int)
    phenotype['sex'] = phenotype['sex'].fillna(0).astype(int)
    return phenotype


def build_covariate_table(dataset, phenogeno, study_name=None):
    """Build case-control GWAS covariate table safe for PLINK 2 (--covar).

    - Excludes post-outcome / collider variables (PAN_CAN_MONTHS_SURVIVED, DECEASED).
    - Dummy-encodes nominal categorical `race` (preserving NA when race is missing).
    - Adds optional STUDY column for multi-study batch adjustment.
    - Leaves missing values as NaN so callers write `NA` (not `-9`) for PLINK 2.
    """
    base_cols = ['FID', 'IID', 'AGE', 'race', 'HISTORY_DIABETES', 'BASELINE_BMI', 'BASELINE_WHR', 'PANCREATITIS']
    covar = dataset[base_cols].copy()

    phenogeno_pcs = phenogeno[['SAMPLE_ID', 'PC1', 'PC2', 'PC3']].drop_duplicates(subset=['SAMPLE_ID'])
    covar = pd.merge(covar, phenogeno_pcs, how='left', left_on='IID', right_on='SAMPLE_ID').drop(columns=['SAMPLE_ID'])

    # Dummy-encode nominal categorical `race` instead of treating category codes 1..8 as linear.
    race_missing = covar['race'].isna()
    race_dummies = pd.get_dummies(covar['race'].dropna().astype(int), prefix='race', drop_first=True, dtype=float)
    race_dummies = race_dummies.reindex(covar.index)
    race_dummies.loc[~race_missing] = race_dummies.loc[~race_missing].fillna(0.0)
    covar = pd.concat([covar.drop(columns=['race']), race_dummies], axis=1)

    ordered = ['FID', 'IID', 'PC1', 'PC2', 'PC3', 'AGE']
    if study_name is not None:
        covar['STUDY'] = study_name
        ordered.append('STUDY')
    ordered += list(race_dummies.columns) + ['HISTORY_DIABETES', 'BASELINE_BMI', 'BASELINE_WHR', 'PANCREATITIS']
    return covar[ordered]


def build_survival_table(dataset):
    """Separate case-only survival table (never pass these columns as case-control GWAS covariates)."""
    cols = [
        'FID', 'IID', 'case', 'AGE', 'AGE_DIAGNOSED', 'AGE_DEATH',
        'AGE_END_FOLLOW', 'DECEASED', 'PAN_CAN_MONTHS_SURVIVED',
    ]
    available = [c for c in cols if c in dataset.columns]
    return dataset.loc[dataset['case'] == 2, available].copy()


def main():
    # Define directories containing consent-group phenotype files
    c1_pheno_data_dir = "/usr/path/to/files/consentgroup1"
    c2_pheno_data_dir = "/usr/path/to/files/consentgroup2"

    c1_form2 = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht000998.v6.p3.c1.f2_rel1.HMB-IRB.txt"), sep="\t", comment="#")
    c2_form2 = pd.read_csv(os.path.join(c2_pheno_data_dir, "phs000200.v11.pht000998.v6.p3.c2.f2_rel1.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    form2 = pd.concat([c1_form2, c2_form2], axis=0, ignore_index=True)

    c1_form30 = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht000999.v6.p3.c1.f30_rel2.HMB-IRB.txt"), sep="\t", comment="#")
    c2_form30 = pd.read_csv(os.path.join(c2_pheno_data_dir, "phs000200.v11.pht000999.v6.p3.c2.f30_rel2.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    form30 = pd.concat([c1_form30, c2_form30], axis=0, ignore_index=True)

    c1_form41 = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht001009.v6.p3.c1.f41_rel1.HMB-IRB.txt"), sep="\t", comment="#")
    c2_form41 = pd.read_csv(os.path.join(c2_pheno_data_dir, "phs000200.v11.pht001009.v6.p3.c2.f41_rel1.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    form41 = pd.concat([c1_form41, c2_form41], axis=0, ignore_index=True)

    c1_form80 = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht001019.v6.p3.c1.f80_rel1.HMB-IRB.txt"), sep="\t", comment="#")
    c2_form80 = pd.read_csv(os.path.join(c2_pheno_data_dir, "phs000200.v11.pht001019.v6.p3.c2.f80_rel1.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    form80 = pd.concat([c1_form80, c2_form80], axis=0, ignore_index=True)

    c1_outc_ct_os = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht003407.v3.p3.c1.outc_ct_os_rel4.HMB-IRB.txt"), sep="\t", comment="#")
    c2_outc_ct_os = pd.read_csv(os.path.join(c2_pheno_data_dir, "phs000200.v11.pht003407.v3.p3.c2.outc_ct_os_rel4.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    outc_ct_os = pd.concat([c1_outc_ct_os, c2_outc_ct_os], axis=0, ignore_index=True)

    c1_outc_cancer_rel4 = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht003404.v3.p3.c1.outc_cancer_rel4.HMB-IRB.txt"), sep="\t", comment="#")
    c2_outc_cancer_rel4 = pd.read_csv(os.path.join(c2_pheno_data_dir, "phs000200.v11.pht003404.v3.p3.c2.outc_cancer_rel4.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    outc_cancer_rel4 = pd.concat([c1_outc_cancer_rel4, c2_outc_cancer_rel4], axis=0, ignore_index=True)

    # Sample-to-subject link files
    WHI_Sample = pd.read_csv(os.path.join(c1_pheno_data_dir, "phs000200.v11.pht001032.v8.p3.WHI_Sample.MULTI.txt"), sep="\t", comment="#")

    # Genotype sample attributes (contains pre-computed sub-study PC1-PC3)
    c1_genopheno_data_dir = "/usr/path/to/files/WHI/746/c1/PhenotypeFiles"
    c2_genopheno_data_dir = "/usr/path/to/files/WHI/746/c2/PhenotypeFiles"

    c1_746_pheno = pd.read_csv(os.path.join(c1_genopheno_data_dir, "phs000746.v2.pht004719.v1.p3.c1.WHI_Imputation_Sample_Attributes.HMB-IRB.txt"), sep="\t", comment="#")
    c2_746_pheno = pd.read_csv(os.path.join(c2_genopheno_data_dir, "phs000746.v2.pht004719.v1.p3.c2.WHI_Imputation_Sample_Attributes.HMB-IRB-NPU.txt"), sep="\t", comment="#")
    phenogeno = pd.concat([c1_746_pheno, c2_746_pheno], axis=0, ignore_index=True)

    # Directories written by convert-mac-module.sh (folder name == prefix)
    study_dirs = {
        "GARNET": "/usr/path/to/files/GARNET",
        "WHIMS": "/usr/path/to/files/WHIMS",
    }

    WHI_Sample_filt_746 = drop_duplicate_samples(
        WHI_Sample[WHI_Sample.STUDY.str.match('phs000746', na=False)]
    )
    my_pheno_file = build_phenotype_table(form2, form30, form41, form80, outc_ct_os, outc_cancer_rel4)

    for study, geno_dir in study_dirs.items():
        geno_samples = pd.read_csv(
            os.path.join(geno_dir, f"{study}_allchr.tsv"),
            sep="\t",
            comment="#",
            names=["FID", "IID", "In-Fam-ID-Dad", "In-Fam-ID-Mum", "SEX", "Pheno"],
        )
        merged = pd.merge(
            geno_samples,
            WHI_Sample_filt_746[['SAMPLE_ID', 'dbGaP_Subject_ID']],
            how='left',
            left_on='FID',
            right_on='SAMPLE_ID',
        )
        merged = drop_duplicate_samples(merged)
        merged = pd.merge(merged, my_pheno_file, how='left', on='dbGaP_Subject_ID')

        pfam = controls_for_matched_subjects(merged)
        pheno = pfam[['FID', 'IID', 'case']].copy()
        covar = build_covariate_table(merged, phenogeno, study_name=study)
        survival = build_survival_table(merged)

        # Write outputs into the convert-mac-module.sh directory.
        # Use na_rep='NA' for covariates so PLINK 2 does not hit -9 range conflicts.
        pheno.to_csv(os.path.join(geno_dir, f"{study}_pheno.tsv"), sep='\t', index=False)
        covar.to_csv(os.path.join(geno_dir, f"{study}_covar.tsv"), sep='\t', index=False, na_rep='NA')
        survival.to_csv(os.path.join(geno_dir, f"{study}_survival.tsv"), sep='\t', index=False, na_rep='NA')
        pfam.to_csv(os.path.join(geno_dir, f"{study}_allchr.pfam"), sep='\t', index=False, header=False)


if __name__ == "__main__":
    main()
