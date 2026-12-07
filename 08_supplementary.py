#!/usr/bin/env python3
"""10 - assemble the supplementary workbook.

Supplementary tables are numbered in the order they are first cited in the
manuscript, so the internal T numbers below differ from the S numbers.
"""
import pandas as pd

from _common import D, T

ROOT = T.parent
SUPP = ROOT / "04_supplementary"

SHEETS = [
    ("S1", "T11_sample_clade_table.tsv", "Per-run clade assignment (the analysis exposure)"),
    ("S2", "T5_assay_agreement.tsv", "Amplicon vs whole-genome clade-call agreement, 167 patients with both assays"),
    ("S3", "T10_wgs_microbe_calls.tsv", "Per-patient non-host whole-genome marker calls"),
    ("S4", "T13_kaplan_meier.tsv", "Kaplan-Meier summary and log-rank tests"),
    ("S5", "T8_dss_specification_stability.tsv", "The Fna C2 DSS exposure across six model specifications"),
    ("S6", "T7_clade_specificity_cox.tsv", "C2 alone / C1 alone / joint Cox models, DSS and OS"),
    ("S7", "T14_competing_risks.tsv", "Cause-specific and Fine-Gray models, with other-cause death as negative control"),
    ("S8", "T15_dss_robustness.tsv", "Robustness of the stage-adjusted estimate; dose-response; proportional hazards"),
    ("S9", "T16_depth_vs_detection.tsv", "Clade detection by sequencing-depth quartile"),
    ("S10", "T1_positive_control.tsv", "Pre-specified positive control: tumour vs adjacent normal, 246 pairs"),
    ("S11", "T3_reference_asymmetry.tsv", "Sensitivity: C2 reference subsampled to the 8 variants available for C1, 200 iterations"),
    ("S12", "T4_sensitivity_scenarios.tsv", "Six pre-specified sensitivity scenarios"),
    ("S13", "T2_primary_and_secondary.tsv", "Primary and secondary endpoints (see the caveat column)"),
    ("S14", "T6_icr_class_by_clade.tsv", "ICR class distribution by Fna C2"),
    ("S15", "T9_genus_vs_clade_dss.tsv", "Genus vs Fna C2 on DSS, binary and log abundance, with Harrell C-index"),
    ("S16", "T9b_genus_vs_clade_summary.tsv", "The genus-vs-clade comparison as presented in the manuscript"),
    ("S17", "T12_cindex_bootstrap.tsv", "Percentile bootstrap on C-index differences, in-sample and out-of-bag"),
]


def main() -> None:
    SUPP.mkdir(exist_ok=True)
    present = [(s, f, d) for s, f, d in SHEETS if (T / f).exists()]
    missing = [f for _, f, _ in SHEETS if not (T / f).exists()]
    if missing:
        print(f"note: not generated yet, skipped: {missing}")
    out = SUPP / "Supplementary_Tables.xlsx"
    with pd.ExcelWriter(out) as xl:
        pd.DataFrame([{"supplementary_table": s, "source_file": f, "description": d}
                      for s, f, d in present]).to_excel(xl, sheet_name="Contents", index=False)
        for s, f, _ in present:
            pd.read_csv(T / f, sep="\t").to_excel(xl, sheet_name=s, index=False)
    print(f"wrote 04_supplementary/{out.name} ({len(present)} tables)")

    frame = pd.read_csv(D / "derived_survival_frame.tsv", sep="\t")
    f = SUPP / "supplementary_data_patient_level.csv.gz"
    frame.to_csv(f, index=False, compression="gzip")
    print(f"wrote 04_supplementary/{f.name} ({len(frame):,} patients)")


if __name__ == "__main__":
    main()
