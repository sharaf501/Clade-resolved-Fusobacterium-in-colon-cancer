#!/usr/bin/env python3
"""08 - survival robustness analyses requested in the anticipated critique.

  T13  Kaplan-Meier summary and log-rank tests (DSS by Fna C2, by Fna C1; OS by C2)
  T14  Competing risks: cause-specific hazards for cancer death and for death
       from other causes (a negative control), and a Fine-Gray subdistribution
       hazard for cancer death, with and without deaths of unknown cause
  T15  Robustness of the stage-adjusted C2 estimate: complete-case set,
       stage-stratified model, adjustment for sequencing depth, dose-response,
       proportional-hazards test
  T16  Does C2 detection track sequencing depth?

Also writes the per-patient analysis frame (00_data/derived_survival_frame.tsv)
used by the figure script.
"""
import warnings

import numpy as np
import pandas as pd
from lifelines import AalenJohansenFitter, CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy import stats
import statsmodels.formula.api as smf

from _common import ADJ, D, MINAB, T, clade_host_table, design, fit

warnings.filterwarnings("ignore")


def stage_frame(m: pd.DataFrame) -> pd.DataFrame:
    """Per-patient frame with event definitions and the stage covariate."""
    f = m[["patient_id", "run", "c1_pos", "c2_pos", "c1_rel_abundance", "c2_rel_abundance",
           "total_reads", "DSS_MONTHS", "DSS_STATUS", "OS_MONTHS", "OS_STATUS",
           "PATH_TUMOR_STAGE"] + [c for c in ADJ if c in m.columns and c != "PATH_TUMOR_STAGE"]].copy()
    f["dss_t"] = pd.to_numeric(f.DSS_MONTHS, errors="coerce")
    f["os_t"] = pd.to_numeric(f.OS_MONTHS, errors="coerce")
    f["dss_e"] = f.DSS_STATUS.astype(str).str.startswith("1").astype(int)
    f["os_e"] = f.OS_STATUS.astype(str).str.startswith("1").astype(int)
    # cause of death: 1 cancer, 2 other cause, 3 unknown cause, 0 alive
    f["cause"] = np.select(
        [f.dss_e == 1, (f.os_e == 1) & f.DSS_STATUS.notna(), (f.os_e == 1) & f.DSS_STATUS.isna()],
        [1, 2, 3], 0)
    return f


def cox(df, dur, ev, covs, label, strata=None, **kw):
    cols = [dur, ev] + covs + ([strata] if strata else [])
    d = df[cols + [c for c in ("w", "start") if c in df]].dropna()
    d = pd.get_dummies(d, columns=[c for c in covs if d[c].dtype == object], drop_first=True, dtype=float)
    f = CoxPHFitter(**{k: v for k, v in kw.items() if k == "penalizer"}).fit(
        d, duration_col=dur, event_col=ev, strata=[strata] if strata else None,
        weights_col="w" if "w" in d else None, entry_col="start" if "start" in d else None,
        robust="w" in d)
    s = f.summary.loc["c2_pos"] if "c2_pos" in f.summary.index else f.summary.iloc[0]
    return f, {"analysis": label, "n": len(d), "events": int(d[ev].sum()),
               "HR": round(float(s["exp(coef)"]), 3),
               "CI": f"{s['exp(coef) lower 95%']:.2f}-{s['exp(coef) upper 95%']:.2f}",
               "p": float(f"{s['p']:.3g}")}


def censoring_km(time, status):
    """Kaplan-Meier of the censoring distribution, as a step function."""
    k = KaplanMeierFitter().fit(time, event_observed=(status == 0).astype(int))
    sf = k.survival_function_.iloc[:, 0]
    return lambda t: float(sf[sf.index <= t].iloc[-1]) if (sf.index <= t).any() else 1.0, sf.index.values


def fine_gray(df, time, status, covs, label):
    """Fine-Gray subdistribution hazard by weighted Cox on expanded data (Geskus 2011)."""
    G, jumps = censoring_km(df[time].values, df[status].values)
    rows = []
    tmax = df[time].max()
    for _, r in df.iterrows():
        base = {c: r[c] for c in covs}
        if r[status] != 2:
            rows.append({**base, "start": 0.0, "stop": r[time], "ev": int(r[status] == 1), "w": 1.0})
            continue
        s = r[time]
        g_s = G(s - 1e-9)
        rows.append({**base, "start": 0.0, "stop": s, "ev": 0, "w": 1.0})
        cuts = [s] + [j for j in jumps if j > s] + [tmax + 1e-6]
        for a, b in zip(cuts[:-1], cuts[1:]):
            w = G(a) / g_s if g_s > 0 else 0.0
            if w > 0 and b > a:
                rows.append({**base, "start": a, "stop": b, "ev": 0, "w": w})
    x = pd.DataFrame(rows)
    x = x[x.stop > x.start]
    f, row = cox(x, "stop", "ev", covs, label)
    row["n"] = len(df)                      # patients, not expanded rows
    return f, row


def main() -> None:
    m = clade_host_table()
    f = stage_frame(m)
    f.to_csv(D / "derived_survival_frame.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- T13 --
    rows = []
    for expo, endpoint, tcol, ecol in [("c2_pos", "DSS", "dss_t", "dss_e"), ("c1_pos", "DSS", "dss_t", "dss_e"),
                                       ("c2_pos", "OS", "os_t", "os_e")]:
        d = f.dropna(subset=[tcol])
        d = d[d[tcol] > 0]
        pos, neg = d[d[expo] == 1], d[d[expo] == 0]
        lr = logrank_test(pos[tcol], neg[tcol], pos[ecol], neg[ecol])
        surv = {}
        for g, lab in ((pos, "pos"), (neg, "neg")):
            k = KaplanMeierFitter().fit(g[tcol], g[ecol])
            surv[f"{lab}_5y"] = round(float(k.survival_function_at_times(60).iloc[0]), 3)
            ci = k.confidence_interval_survival_function_
            idx = ci.index[ci.index <= 60][-1]
            surv[f"{lab}_5y_ci"] = f"{ci.loc[idx].iloc[0]:.2f}-{ci.loc[idx].iloc[1]:.2f}"
        rows.append({"exposure": expo.replace("_pos", "").upper().replace("C", "Fna C"), "endpoint": endpoint,
                     "n_pos": len(pos), "events_pos": int(pos[ecol].sum()),
                     "n_neg": len(neg), "events_neg": int(neg[ecol].sum()),
                     "surv_5y_pos": surv["pos_5y"], "surv_5y_pos_ci": surv["pos_5y_ci"],
                     "surv_5y_neg": surv["neg_5y"], "surv_5y_neg_ci": surv["neg_5y_ci"],
                     "logrank_p": float(f"{lr.p_value:.3g}")})
    t13 = pd.DataFrame(rows)
    t13.to_csv(T / "T13_kaplan_meier.tsv", sep="\t", index=False)
    print(t13.to_string(index=False))

    # ---------------------------------------------------------------- T14 --
    cr = f.dropna(subset=["os_t"]).copy()
    cr = cr[cr.os_t > 0]
    cr["time"] = np.where(cr.cause == 1, cr.dss_t.fillna(cr.os_t), cr.os_t)
    covs = ["c2_pos", "PATH_TUMOR_STAGE"]
    rows = []
    known = cr[cr.cause != 3].copy()
    for lab, ev in [("cause-specific: cancer death", 1), ("cause-specific: other-cause death (negative control)", 2)]:
        known["e"] = (known.cause == ev).astype(int)
        rows.append(cox(known, "time", "e", covs, lab)[1])
    known["status"] = known.cause
    rows.append(fine_gray(known, "time", "status", covs, "Fine-Gray: cancer death (unknown cause excluded)")[1])
    allc = cr.copy()
    allc["status"] = allc.cause.replace({3: 2})
    rows.append(fine_gray(allc, "time", "status", covs, "Fine-Gray: cancer death (unknown cause as competing)")[1])
    allc["status"] = allc.cause.replace({3: 1, 2: 2})
    rows.append(fine_gray(allc, "time", "status", covs, "Fine-Gray: cancer death (unknown cause as cancer)")[1])
    t14 = pd.DataFrame(rows)
    t14.insert(1, "adjusted_for", "pT stage")
    t14.to_csv(T / "T14_competing_risks.tsv", sep="\t", index=False)
    print(t14.to_string(index=False))

    # cumulative incidence curves for the figure
    cif = []
    for g in (0, 1):
        s = known[known.c2_pos == g]
        for ev, lab in ((1, "cancer death"), (2, "other-cause death")):
            a = AalenJohansenFitter(calculate_variance=False).fit(s.time, s.status, event_of_interest=ev)
            c = a.cumulative_density_.reset_index()
            c.columns = ["time", "cif"]
            c["c2_pos"], c["event"] = g, lab
            cif.append(c)
    pd.concat(cif).to_csv(D / "derived_cif.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- T15 --
    d = f.dropna(subset=["dss_t"])
    d = d[d.dss_t > 0].copy()
    d["stage"] = d.PATH_TUMOR_STAGE
    rows = []
    rows.append(cox(d, "dss_t", "dss_e", ["c2_pos", "stage"], "reference: stage-adjusted (all patients)")[1])
    cc = d.dropna(subset=[c for c in ADJ if c in d.columns])
    rows.append(cox(cc, "dss_t", "dss_e", ["c2_pos", "stage"], "stage-adjusted, complete-case set for full plan")[1])
    rows.append(cox(d, "dss_t", "dss_e", ["c2_pos"], "stratified by stage", strata="stage")[1])
    d["log_depth"] = np.log10(d.total_reads)
    rows.append(cox(d, "dss_t", "dss_e", ["c2_pos", "stage", "log_depth"], "stage + log10 sequencing depth")[1])
    hi = d[d.c2_pos == 1].c2_rel_abundance.median()
    d["c2_level"] = np.where(d.c2_pos == 0, "0_neg", np.where(d.c2_rel_abundance < hi, "1_low", "2_high"))
    dd = pd.get_dummies(d[["dss_t", "dss_e", "c2_level", "stage"]], columns=["c2_level", "stage"],
                        drop_first=True, dtype=float)
    fdr = CoxPHFitter().fit(dd, "dss_t", "dss_e")
    for lev in ("c2_level_1_low", "c2_level_2_high"):
        s = fdr.summary.loc[lev]
        rows.append({"analysis": f"dose-response: C2 {'below' if 'low' in lev else 'at/above'} median abundance vs C2-negative",
                     "n": len(dd), "events": int(dd.dss_e.sum()), "HR": round(float(s["exp(coef)"]), 3),
                     "CI": f"{s['exp(coef) lower 95%']:.2f}-{s['exp(coef) upper 95%']:.2f}", "p": float(f"{s['p']:.3g}")})
    d["c2_ord"] = d.c2_level.str[0].astype(int)
    rows.append(cox(d.assign(c2_pos=d.c2_ord), "dss_t", "dss_e", ["c2_pos", "stage"],
                    "dose-response: trend per level (neg/low/high)")[1])
    fph, _ = cox(d, "dss_t", "dss_e", ["c2_pos", "stage"], "ph")
    dd2 = pd.get_dummies(d[["dss_t", "dss_e", "c2_pos", "stage"]], columns=["stage"], drop_first=True, dtype=float)
    ph = proportional_hazard_test(CoxPHFitter().fit(dd2, "dss_t", "dss_e"), dd2, time_transform="rank")
    php = float(ph.summary.loc["c2_pos", "p"])
    t15 = pd.DataFrame(rows)
    t15["note"] = ""
    t15.loc[0, "note"] = f"Schoenfeld test of proportional hazards for C2: p = {php:.2f}"
    t15.loc[t15.analysis.str.startswith("dose-response: C2"), "note"] = f"median C2 relative abundance among positives = {hi:.4f}"
    t15.to_csv(T / "T15_dss_robustness.tsv", sep="\t", index=False)
    print(t15.to_string(index=False))

    # ---------------------------------------------------------------- T16 --
    runs = pd.read_csv(D / "sample_clade_table.tsv", sep="\t")
    from _common import load_link
    runs = runs.merge(load_link(), on="run", how="left")
    tum = runs[runs.tissue == "tumour"].copy()
    tum["log_depth"] = np.log10(tum.total_reads)
    q = pd.qcut(tum.total_reads, 4, labels=["Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"])
    tab = tum.groupby(q, observed=True).agg(n=("run", "size"), median_reads=("total_reads", "median"),
                                            c2_detected=("c2_present", "mean"), c1_detected=("c1_present", "mean"))
    tab["c2_detected"] = (100 * tab.c2_detected).round(1)
    tab["c1_detected"] = (100 * tab.c1_detected).round(1)
    lg = smf.logit("c2 ~ log_depth", data=tum.assign(c2=tum.c2_present.astype(int))).fit(disp=0)
    rho = stats.spearmanr(tum.total_reads, tum.c2_rel_abundance)
    tab = tab.reset_index().rename(columns={"total_reads": "depth_quartile"})
    tab["note"] = ""
    tab.loc[0, "note"] = (f"logistic OR per 10-fold depth = {np.exp(lg.params['log_depth']):.2f} "
                          f"(p = {lg.pvalues['log_depth']:.2f}); Spearman depth vs C2 abundance rho = "
                          f"{rho.statistic:.3f} (p = {rho.pvalue:.2f}); tumour runs n = {len(tum)}")
    tab.to_csv(T / "T16_depth_vs_detection.tsv", sep="\t", index=False)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
