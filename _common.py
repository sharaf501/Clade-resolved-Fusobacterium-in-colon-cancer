"""Shared loading and Cox helpers for scripts 03-05."""
import pathlib, re
import numpy as np, pandas as pd
from lifelines import CoxPHFitter

ROOT = pathlib.Path(__file__).resolve().parents[1]
D, T = ROOT/"00_data", ROOT/"03_tables"
MINAB = 0.0005                       # presence threshold, relative abundance
ADJ = ["CMS", "PATH_TUMOR_STAGE", "TMB_NONSYNONYMOUS", "AGE_AT_DX", "SEX",
       "TUMOR_ANATOMIC_LOCATION"]    # pre-specified adjustment set

def load_link():
    ri = pd.read_csv(D/"sra_runinfo.csv")
    BC = re.compile(r"(?P<pat>P\d{4})-(?P<samp>PT|AN)")
    return pd.DataFrame([
        {"run": r.Run,
         "patient_id": (m.group("pat") if (m := BC.search(str(r.SampleName))) else None),
         "tissue": {"PT": "tumour", "AN": "adjacent_normal"}.get(m.group("samp")) if m else None}
        for r in ri.itertuples()])

def load_clin():
    # dtype=str throughout: the cBioPortal API returns every clinical value as a
    # string, and stage / CMS / location must stay categorical.  Reading the
    # cached TSV with inferred dtypes would silently turn stage into a
    # continuous covariate and change every adjusted estimate.
    return pd.read_csv(D/"clinical_wide.tsv", sep="\t", index_col=0, dtype=str)

def load_clades():
    return pd.read_csv(D/"sample_clade_table.tsv", sep="\t")

def load_genus():
    g = pd.read_csv(D/"genus_fusobacterium.tsv", sep="\t")
    g["patient_id"] = (g["sample"].astype(str).str.extract(r"^(\d+)")[0]
                       .astype(int).map(lambda x: f"P{x:04d}"))
    return g

def clade_host_table():
    """Tumour samples with clade calls and host variables (no genus join).

    This is the analysis set for the clade-specificity models: restricting to
    patients who also have genus-level data would discard patients for no
    reason, so scripts 03 and 04 deliberately use different sets.
    """
    cl = load_clades().merge(load_link(), on="run", how="left")
    tum = cl[cl.tissue == "tumour"].drop_duplicates("patient_id")
    m = tum.merge(load_clin(), left_on="patient_id", right_index=True, how="inner")
    m["c2_pos"] = (m.c2_rel_abundance >= MINAB).astype(int)
    m["c1_pos"] = (m.c1_rel_abundance >= MINAB).astype(int)
    return m

def tumour_host_table():
    """Tumour samples with clade calls, genus abundance and host variables."""
    cl = load_clades().merge(load_link(), on="run", how="left").dropna(subset=["patient_id", "tissue"])
    gc = load_genus().merge(cl[["patient_id", "tissue", "c1_rel_abundance", "c2_rel_abundance"]],
                            on=["patient_id", "tissue"], how="inner")
    mm = gc[gc.tissue == "tumour"].merge(load_clin(), left_on="patient_id",
                                         right_index=True, how="inner")
    mm["c2_pos"]    = (mm.c2_rel_abundance >= MINAB).astype(int)
    mm["c1_pos"]    = (mm.c1_rel_abundance >= MINAB).astype(int)
    mm["genus_pos"] = (mm.fuso_rel          >= MINAB).astype(int)
    mm["c2_log"]    = np.log10(mm.c2_rel_abundance + 1e-6)
    mm["genus_log"] = np.log10(mm.fuso_rel + 1e-6)
    return mm

def design(m, tcol, scol, exposures, adjust):
    d = m[[tcol, scol] + list(exposures) + [c for c in adjust if c in m.columns]].copy()
    d["event"] = d[scol].astype(str).str.startswith("1").astype(int)
    d = d.drop(columns=[scol]).rename(columns={tcol: "T"})
    for c in ("TMB_NONSYNONYMOUS", "AGE_AT_DX", "T"):
        if c in d: d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[d["T"] > 0].dropna()
    for c in [c for c in d.columns if d[c].dtype == object]:
        vc = d[c].value_counts()
        d[c] = d[c].where(d[c].isin(vc[vc >= 10].index), "other")   # rare-level pooling
    return pd.get_dummies(d, columns=[c for c in d.columns if d[c].dtype == object],
                          drop_first=True)

def fit(d, exposures, label, penalizer=0.0, cindex=False):
    f = CoxPHFitter(penalizer=penalizer).fit(d, duration_col="T", event_col="event")
    out = []
    for e in exposures:
        s = f.summary.loc[e]
        row = {"model": label, "term": e, "n": len(d), "events": int(d.event.sum()),
               "HR": round(float(s["exp(coef)"]), 3),
               "CI": f"{s['exp(coef) lower 95%']:.2f}-{s['exp(coef) upper 95%']:.2f}",
               "p": round(float(s["p"]), 4)}
        if cindex: row["C_index"] = round(f.concordance_index_, 4)
        out.append(row)
    return out
