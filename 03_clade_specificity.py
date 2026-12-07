#!/usr/bin/env python3
"""03 - is the survival association specific to Fna C2, and how stable is it?

Outputs
  03_tables/T7_clade_specificity_cox.tsv       C2 alone / C1 alone / joint, DSS and OS
  03_tables/T8_dss_specification_stability.tsv the same exposure across specifications
"""
import pandas as pd
from _common import clade_host_table, design, fit, ADJ, T

m = clade_host_table()

rows = []
for tcol, scol, lab in [("DSS_MONTHS", "DSS_STATUS", "DSS"), ("OS_MONTHS", "OS_STATUS", "OS")]:
    for exps, name in [(["c2_pos"], "C2 alone"), (["c1_pos"], "C1 alone"),
                       (["c1_pos", "c2_pos"], "C1+C2 jointly")]:
        d = design(m, tcol, scol, exps, ADJ)
        for r in fit(d, exps, name, penalizer=0.1):
            rows.append({"endpoint": lab, **r})
R = pd.DataFrame(rows)[["endpoint", "model", "term", "n", "events", "HR", "CI", "p"]]
R.to_csv(T/"T7_clade_specificity_cox.tsv", sep="\t", index=False)
print(R.to_string(index=False))

# --- specification stability for the single C2 exposure, DSS ------------------
specs = [("unadjusted",          [],                       0.0),
         ("stage only",          ["PATH_TUMOR_STAGE"],     0.0),
         ("stage + age + sex",   ["PATH_TUMOR_STAGE", "AGE_AT_DX", "SEX"], 0.0),
         ("full plan (pen 0.1)", ADJ,                      0.1),
         ("full plan (pen 0.0)", ADJ,                      0.0),
         ("full plan (pen 0.5)", ADJ,                      0.5)]
rows = []
for label, adj, pen in specs:
    d = design(m, "DSS_MONTHS", "DSS_STATUS", ["c2_pos"], adj)
    r = fit(d, ["c2_pos"], label, penalizer=pen)[0]
    ncov = d.shape[1] - 3                      # minus T, event, exposure
    rows.append({"specification": label, "n": r["n"], "events": r["events"],
                 "covariate_cols": ncov + 1,
                 "events_per_variable": round(r["events"] / (ncov + 1), 1),
                 "HR": r["HR"], "CI": r["CI"], "p": r["p"]})
S = pd.DataFrame(rows)
S.to_csv(T/"T8_dss_specification_stability.tsv", sep="\t", index=False)
print(S.to_string(index=False))
