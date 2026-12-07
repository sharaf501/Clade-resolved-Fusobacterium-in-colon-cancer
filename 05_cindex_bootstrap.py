#!/usr/bin/env python3
"""07 - bootstrap confidence intervals on the difference in Harrell C-index
between genus-level Fusobacterium and Fna C2 clade models (DSS, stage-adjusted).

The point estimates in T9 differ by hundredths; this script asks whether that
difference is distinguishable from zero at 43 events. Two readings are given
for every contrast:

  apparent  - fit and evaluate on the same bootstrap resample. Optimistic,
              but it is the quantity T9 reports, so its spread is the right
              uncertainty for the numbers in the paper.
  out-of-bag- fit on the resample, evaluate on the patients left out. The
              honest reading for "does adding clade buy anything", because
              in-sample C-index can only rise when a covariate is added.

The design matrix is built once from the full cohort and its rows are
resampled, so the dummy coding and the rare-level pooling are identical in
every replicate.

Output: 03_tables/T12_cindex_bootstrap.tsv
"""
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from _common import tumour_host_table, design, T

B = 2000
SEED = 20261129
rng = np.random.default_rng(SEED)

mm = tumour_host_table()
# one design matrix holding every exposure, so all models share rows and coding
full = design(mm, "DSS_MONTHS", "DSS_STATUS",
              ["genus_pos", "c2_pos", "genus_log", "c2_log"], ["PATH_TUMOR_STAGE"])
covars = [c for c in full.columns if c not in
          ("T", "event", "genus_pos", "c2_pos", "genus_log", "c2_log")]
n, nev = len(full), int(full.event.sum())
print(f"n = {n}, events = {nev}, adjustment columns = {len(covars)}")

def cidx(train, test, exposures):
    """Fit on train, return Harrell C-index on test."""
    cols = list(exposures) + covars + ["T", "event"]
    f = CoxPHFitter(penalizer=0.0).fit(train[cols], duration_col="T", event_col="event")
    risk = f.predict_partial_hazard(test[cols])
    return concordance_index(test["T"], -risk, test["event"])

CONTRASTS = [
    ("C2 (binary) minus genus (binary)",        ["c2_pos"],               ["genus_pos"]),
    ("C2 (log) minus genus (log)",              ["c2_log"],               ["genus_log"]),
    ("genus + clade minus genus (binary)",      ["genus_pos", "c2_pos"],  ["genus_pos"]),
    ("genus + clade minus genus (log)",         ["genus_log", "c2_log"],  ["genus_log"]),
    ("genus + clade minus C2 alone (binary)",   ["genus_pos", "c2_pos"],  ["c2_pos"]),
    ("genus + clade minus C2 alone (log)",      ["genus_log", "c2_log"],  ["c2_log"]),
]

point = {}
for label, a, b in CONTRASTS:
    point[label] = cidx(full, full, a) - cidx(full, full, b)

app = {k: [] for k, _, _ in CONTRASTS}
oob = {k: [] for k, _, _ in CONTRASTS}
failed = 0
idx = np.arange(n)
for it in range(B):
    take = rng.integers(0, n, n)
    tr = full.iloc[take]
    if tr.event.sum() < 10:                       # degenerate resample
        failed += 1; continue
    out = full.iloc[np.setdiff1d(idx, np.unique(take))]
    ok_oob = len(out) > 20 and out.event.sum() >= 5
    try:
        for label, a, b in CONTRASTS:
            app[label].append(cidx(tr, tr, a) - cidx(tr, tr, b))
            if ok_oob:
                oob[label].append(cidx(tr, out, a) - cidx(tr, out, b))
    except Exception:
        failed += 1
    if (it + 1) % 250 == 0:
        print(f"  {it+1}/{B} replicates")

def summarise(label, v, kind):
    v = np.asarray(v)
    lo, hi = np.percentile(v, [2.5, 97.5])
    return {"contrast": label, "reading": kind, "point_estimate": round(point[label], 4),
            "bootstrap_median": round(float(np.median(v)), 4),
            "ci_low": round(float(lo), 4), "ci_high": round(float(hi), 4),
            "pr_difference_positive": round(float((v > 0).mean()), 3),
            "ci_includes_zero": bool(lo < 0 < hi), "replicates": len(v)}

rows = [summarise(k, app[k], "apparent (in-sample)") for k, _, _ in CONTRASTS] + \
       [summarise(k, oob[k], "out-of-bag")          for k, _, _ in CONTRASTS]
R = pd.DataFrame(rows)
R.insert(0, "n", n); R.insert(1, "events", nev)
R.to_csv(T/"T12_cindex_bootstrap.tsv", sep="\t", index=False)
print(f"\nfailed/degenerate replicates: {failed}")
print(R.to_string(index=False))
