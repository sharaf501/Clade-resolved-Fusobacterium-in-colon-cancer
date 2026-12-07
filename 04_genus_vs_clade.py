#!/usr/bin/env python3
"""04 - does clade resolution beat genus-level Fusobacterium detection?

Compares the authors' own genus abundances against the Fna C2 clade calls on
paired tumour-normal enrichment, on agreement, and on disease-specific survival.

Outputs
  03_tables/T9_genus_vs_clade_dss.tsv      Cox models and Harrell C-index
  03_tables/T9b_genus_vs_clade_summary.tsv the comparison as presented in the paper
"""
import numpy as np, pandas as pd
from scipy import stats
from _common import (load_clades, load_link, load_genus, tumour_host_table,
                     design, fit, MINAB, T)

# --- paired tumour vs adjacent normal, all three markers ----------------------
cl = load_clades().merge(load_link(), on="run", how="left").dropna(subset=["patient_id", "tissue"])
gc = load_genus().merge(cl[["patient_id", "tissue", "c1_rel_abundance", "c2_rel_abundance"]],
                        on=["patient_id", "tissue"], how="inner")
w = gc.pivot_table(index="patient_id", columns="tissue",
                   values=["fuso_rel", "c1_rel_abundance", "c2_rel_abundance"])
paired = {}
for col, lab in [("fuso_rel", "genus"), ("c2_rel_abundance", "Fna C2"), ("c1_rel_abundance", "Fna C1")]:
    t, n = w[(col, "tumour")], w[(col, "adjacent_normal")]
    ok = t.notna() & n.notna()
    t, n = t[ok], n[ok]
    p = stats.wilcoxon(t, n, zero_method="wilcox").pvalue
    paired[lab] = (int((t > n).sum()), int((t < n).sum()), p, int(ok.sum()))
    print(lab, paired[lab])

# --- tumour-level agreement ---------------------------------------------------
mm = tumour_host_table()
n_g, n_c2 = int(mm.genus_pos.sum()), int(mm.c2_pos.sum())
g_only = int(((mm.genus_pos == 1) & (mm.c2_pos == 0)).sum())
c_only = int(((mm.c2_pos == 1) & (mm.genus_pos == 0)).sum())
rho_c2 = stats.spearmanr(mm.fuso_rel, mm.c2_rel_abundance).statistic
rho_c1 = stats.spearmanr(mm.fuso_rel, mm.c1_rel_abundance).statistic

# --- survival: genus vs clade, stage-adjusted ---------------------------------
rows = []
for exps, label in [(["genus_pos"], "genus only (binary)"),
                    (["c2_pos"], "C2 only (binary)"),
                    (["genus_pos", "c2_pos"], "genus + C2 jointly"),
                    (["genus_log"], "genus only (log abundance)"),
                    (["c2_log"], "C2 only (log abundance)"),
                    (["genus_log", "c2_log"], "genus + C2 (log) jointly")]:
    d = design(mm, "DSS_MONTHS", "DSS_STATUS", exps, ["PATH_TUMOR_STAGE"])
    rows += fit(d, exps, label, cindex=True)
G = pd.DataFrame(rows)
G.to_csv(T/"T9_genus_vs_clade_dss.tsv", sep="\t", index=False)
print(G.to_string(index=False))

q = lambda m, t: G[(G.model == m) & (G.term == t)].iloc[0]
f = lambda r: f"HR {r.HR} ({r.CI}) p={r.p}"
npair = paired["genus"][3]
c1cox = pd.read_csv(T/"T7_clade_specificity_cox.tsv", sep="\t")
c1row = c1cox[(c1cox.endpoint == "DSS") & (c1cox.model == "C1 alone")].iloc[0]
pr = lambda k: f"{paired[k][0]} up / {paired[k][1]} down, p={paired[k][2]:.1e}"
summ = pd.DataFrame([
 {"comparison": f"tumour vs adjacent normal (paired, n={npair})",
  "genus": pr("genus"), "Fna C2": pr("Fna C2"), "Fna C1": pr("Fna C1")},
 {"comparison": f"patients positive at {MINAB*100:g}% (tumours, n={len(mm)})",
  "genus": n_g, "Fna C2": n_c2, "Fna C1": "-"},
 {"comparison": "positive on one marker only",
  "genus": f"{g_only} genus+ / C2-", "Fna C2": f"{c_only} C2+ / genus-", "Fna C1": "-"},
 {"comparison": "Spearman with genus abundance (tumours)",
  "genus": "1.00", "Fna C2": round(rho_c2, 3), "Fna C1": round(rho_c1, 3)},
 {"comparison": f"DSS stage-adjusted, binary ({int(q('C2 only (binary)','c2_pos').events)} events)",
  "genus": f(q("genus only (binary)", "genus_pos")), "Fna C2": f(q("C2 only (binary)", "c2_pos")),
  "Fna C1": f"HR {c1row.HR} ({c1row.CI}) p={c1row.p}"},
 {"comparison": "DSS joint model, binary",
  "genus": f"HR {q('genus + C2 jointly','genus_pos').HR} p={q('genus + C2 jointly','genus_pos').p}",
  "Fna C2": f"HR {q('genus + C2 jointly','c2_pos').HR} p={q('genus + C2 jointly','c2_pos').p}",
  "Fna C1": "-"},
 {"comparison": "Harrell C-index",
  "genus": f"{q('genus only (binary)','genus_pos').C_index} (binary) / {q('genus only (log abundance)','genus_log').C_index} (log)",
  "Fna C2": f"{q('C2 only (binary)','c2_pos').C_index} (binary) / {q('C2 only (log abundance)','c2_log').C_index} (log)",
  "Fna C1": "-"},
 {"comparison": "C-index, genus + clade together",
  "genus": f"{q('genus + C2 jointly','c2_pos').C_index} (binary) / {q('genus + C2 (log) jointly','c2_log').C_index} (log)",
  "Fna C2": "-", "Fna C1": "-"}])
summ.to_csv(T/"T9b_genus_vs_clade_summary.tsv", sep="\t", index=False)
print(summ.to_string(index=False))
