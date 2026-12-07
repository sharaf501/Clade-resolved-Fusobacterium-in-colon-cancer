#!/usr/bin/env python3
"""01 — fetch every public input this analysis needs into ../00_data.

  * genus-level OTU/taxonomy tables for AC-ICAM (FigShare 16944775)
  * SRA run metadata for PRJNA941834 (run -> patient -> tissue)
  * AC-ICAM clinical variables from cBioPortal (study coad_silu_2022)

The per-sample clade calls (sample_clade_table.tsv) are NOT fetched here:
they are produced by the upstream cluster pipeline (see 06_documentation/
HOW_THIS_RELATES_TO_THE_CLUSTER_PACKAGE.md) and must be placed in ../00_data.
"""
import io, pathlib, re, sys
import pandas as pd, requests

D = pathlib.Path(__file__).resolve().parents[1] / "00_data"
D.mkdir(exist_ok=True)

FIGSHARE = {
    "16S_AC-ICAM246_Tumor_OTU_table_and_tax_table.Rdata":
        "https://ndownloader.figshare.com/files/38866077",
    "16S_AC-ICAM246_Normal_Colon_OTU_table_and_tax_table.Rdata":
        "https://ndownloader.figshare.com/files/38866074",
}
for name, url in FIGSHARE.items():
    p = D / name
    if p.exists():
        print(f"[skip] {name}"); continue
    r = requests.get(url, timeout=600); r.raise_for_status()
    p.write_bytes(r.content); print(f"[get ] {name} {len(r.content)/1e6:.1f} MB")

p = D / "sra_runinfo.csv"
if not p.exists():
    r = requests.get("https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo",
                     params={"acc": "PRJNA941834"}, timeout=600)
    r.raise_for_status(); p.write_text(r.text)
print(f"[ok  ] sra_runinfo.csv  {len(pd.read_csv(p))} runs")

p = D / "clinical_wide.tsv"
if not p.exists():
    B = "https://www.cbioportal.org/api"
    frames = []
    for lvl in ("SAMPLE", "PATIENT"):
        d = pd.DataFrame(requests.get(
            f"{B}/studies/coad_silu_2022/clinical-data",
            params={"clinicalDataType": lvl, "projection": "SUMMARY",
                    "pageSize": 10000000}, timeout=600).json())
        d["pid"] = d.patientId.astype(str).str.extract(r"(P\d{4})")[0]
        frames.append(d.pivot_table(index="pid", columns="clinicalAttributeId",
                                    values="value", aggfunc="first"))
    frames[0].combine_first(frames[1]).to_csv(p, sep="\t")
print(f"[ok  ] clinical_wide.tsv  {len(pd.read_csv(p, sep=chr(9)))} patients")

if not (D / "sample_clade_table.tsv").exists():
    sys.exit("\nMISSING: 00_data/sample_clade_table.tsv — copy it from the "
             "cluster pipeline output before running 03/04.")
print("[ok  ] sample_clade_table.tsv present")
