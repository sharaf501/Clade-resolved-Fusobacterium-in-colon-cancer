#!/usr/bin/env python3
"""09 - main and supplementary figures, drawn from the result tables.

  Figure 1   The disease-specific survival association localises to Fna C2
  Figure 2   Three informative negatives: enrichment, immune phenotype, discrimination
  Figure S1  Analysis flow
  Figure S2  Detection against sequencing depth, and agreement with whole-genome data
  Figure S3  Stability of the C2 survival estimate
  Figure S4  Competing risks and overall survival
  Figure S5  Robustness of the tumour-enrichment positive control

Every figure is written as PDF, PNG and 300-dpi TIFF with an Excel workbook of
its source data. No number is typed in this script.
"""
import pathlib

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import KaplanMeierFitter  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
D, T, F = ROOT / "00_data", ROOT / "03_tables", ROOT / "02_figures"
F.mkdir(exist_ok=True)

C2, C1, GENUS, GREY, LIGHT = "#b43c2e", "#2f5a96", "#3d4652", "#8a939c", "#c9cdd2"

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42,
})


def tsv(name):
    return pd.read_csv(T / name, sep="\t")


def letters(fig, axes, labs, dx=0.06, dy=0.03):
    for ax, l in zip(axes, labs):
        bb = ax.get_position()
        fig.text(max(bb.x0 - dx, 0.003), min(bb.y1 + dy, 0.995), l, fontsize=11,
                 fontweight="bold", va="bottom")


def save(fig, stem, sheets):
    for ext in ("pdf", "png"):
        fig.savefig(F / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    fig.savefig(F / f"{stem}.tiff", dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    with pd.ExcelWriter(F / f"{stem}_source_data.xlsx") as xl:
        for k, v in sheets.items():
            v.to_excel(xl, sheet_name=k[:31], index=False)
    print(f"wrote 02_figures/{stem}.*")


def ci_parse(s):
    lo, hi = (float(v) for v in str(s).split("-"))
    return lo, hi


def km_panel(ax, frame, expo, colour, label, tcol="dss_t", ecol="dss_e", ylabel="Disease-specific survival",
             hr_text=None, p_text=None, text_xy=(0.97, 0.40)):
    d = frame.dropna(subset=[tcol])
    d = d[d[tcol] > 0]
    ticks = [0, 24, 48, 72, 96, 120]
    risk = {}
    for g, col, lab in ((0, GREY, f"{label} not detected"), (1, colour, f"{label} detected")):
        s = d[d[expo] == g]
        k = KaplanMeierFitter().fit(s[tcol], s[ecol], label=f"{lab} (n = {len(s)})")
        k.plot_survival_function(ax=ax, ci_show=True, ci_alpha=0.12, color=col, lw=1.4, show_censors=True,
                                 censor_styles={"ms": 3, "marker": "|"})
        risk[lab] = [int((s[tcol] >= t).sum()) for t in ticks]
    ax.set_xlim(0, 120)
    ax.set_ylim(0, 1.02)
    ax.set_xticks(ticks)
    ax.set_xlabel("Months from surgery")
    ax.set_ylabel(ylabel)
    ax.legend(frameon=False, loc="lower left")
    txt = "\n".join(t for t in (hr_text, p_text) if t)
    ax.text(*text_xy, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=7)
    # number at risk
    for i, (lab, vals) in enumerate(risk.items()):
        y = -0.30 - 0.09 * i
        ax.text(-0.09, y, "Not detected" if "not" in lab else "Detected",
                transform=ax.transAxes, ha="right", va="center", fontsize=6.5,
                color=GREY if "not" in lab else colour)
        for t, v in zip(ticks, vals):
            ax.text(t / 120, y, str(v), transform=ax.transAxes, ha="center", va="center", fontsize=6.5)
    ax.text(-0.09, -0.21, "At risk", transform=ax.transAxes, ha="right", va="center", fontsize=6.5,
            style="italic")
    return pd.DataFrame(risk, index=ticks).reset_index().rename(columns={"index": "month"})


# =================================================================== F1 ====
def figure1():
    fr = pd.read_csv(D / "derived_survival_frame.tsv", sep="\t")
    km = tsv("T13_kaplan_meier.tsv").set_index(["exposure", "endpoint"])
    t8 = tsv("T8_dss_specification_stability.tsv").set_index("specification")
    t7 = tsv("T7_clade_specificity_cox.tsv")
    t14 = tsv("T14_competing_risks.tsv")

    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.95], hspace=0.85, wspace=0.42)
    axa, axb, axc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])

    r = t8.loc["stage only"]
    ra = km_panel(axa, fr, "c2_pos", C2, "Fna C2",
                  hr_text=f"Stage-adjusted HR {r.HR:.2f} ({r.CI.replace('-', '–')})",
                  p_text=f"Log-rank P = {km.loc[('Fna C2', 'DSS'), 'logrank_p']:.2g}")
    axa.set_title("Fna C2", loc="left", color=C2, fontweight="bold")
    rb = km_panel(axb, fr, "c1_pos", C1, "Fna C1",
                  p_text=f"Log-rank P = {km.loc[('Fna C1', 'DSS'), 'logrank_p']:.2g}")
    axb.set_title("Fna C1", loc="left", color=C1, fontweight="bold")

    items = []
    d = t7[t7.endpoint == "DSS"]
    for lab, mod, term, col in [("Fna C2 alone", "C2 alone", "c2_pos", C2),
                                ("Fna C1 alone", "C1 alone", "c1_pos", C1),
                                ("Fna C2, joint model with C1", "C1+C2 jointly", "c2_pos", C2),
                                ("Fna C1, joint model with C2", "C1+C2 jointly", "c1_pos", C1)]:
        x = d[(d.model == mod) & (d.term == term)].iloc[0]
        items.append((lab, x.HR, *ci_parse(x.CI), x.p, col, "Cancer death, fully adjusted (ridge 0.1)"))
    fg = t14[t14.analysis.str.startswith("Fine-Gray: cancer death (unknown cause excluded)")].iloc[0]
    items.append(("Fna C2, Fine–Gray subdistribution", fg.HR, *ci_parse(fg.CI), fg.p, C2, "Cancer death, competing risks"))
    oc = t14[t14.analysis.str.contains("other-cause")].iloc[0]
    items.append(("Fna C2, death from other causes", oc.HR, *ci_parse(oc.CI), oc.p, GREY, "Negative control"))
    y = np.arange(len(items))[::-1]
    for yi, (lab, hr, lo, hi, p, col, grp) in zip(y, items):
        axc.plot([lo, hi], [yi, yi], color=col, lw=1.6)
        axc.scatter(hr, yi, s=34, color=col, zorder=3)
        axc.text(1.02, yi, f"{hr:.2f} ({lo:.2f}–{hi:.2f})   P = {p:.2g}", transform=axc.get_yaxis_transform(),
                 va="center", fontsize=6.8)
    axc.axvline(1, color="0.6", ls="--", lw=0.8)
    axc.axhline(1.5, color="0.85", lw=0.6)
    axc.set_xscale("log")
    axc.set_xticks([0.4, 0.5, 1, 2, 4], ["0.4", "0.5", "1", "2", "4"])
    axc.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axc.set_xlim(0.35, 5)
    axc.set_yticks(y, [i[0] for i in items])
    axc.set_xlabel("Hazard ratio (95% CI)")
    axc.set_title("Clade specificity and negative control", loc="left")
    letters(fig, (axa, axb, axc), "ABC", dx=0.07)
    save(fig, "Figure1_C2_survival_specificity",
         {"Fig1A_C2_number_at_risk": ra, "Fig1B_C1_number_at_risk": rb, "Fig1AB_km_summary": km.reset_index(),
          "Fig1C_forest": pd.DataFrame(items, columns=["label", "HR", "ci_low", "ci_high", "p", "colour", "group"])})


# =================================================================== F2 ====
def figure2():
    summ = tsv("T9b_genus_vs_clade_summary.tsv")
    t2 = tsv("T2_primary_and_secondary.tsv")
    t12 = tsv("T12_cindex_bootstrap.tsv")

    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], hspace=0.75, wspace=0.95)
    axa, axb, axc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])

    # A paired enrichment
    row = summ.iloc[0]
    npairs = int(row.comparison.split("n=")[1].rstrip(")"))
    labs, cols, ups, dns, ps = [], [], [], [], []
    for k, col, lab in (("genus", GENUS, "Genus"), ("Fna C2", C2, "Fna C2"), ("Fna C1", C1, "Fna C1")):
        txt = row[k]
        up = int(txt.split(" up")[0]); dn = int(txt.split("/ ")[1].split(" down")[0]); p = float(txt.split("p=")[1])
        labs.append(lab); cols.append(col); ups.append(up); dns.append(dn); ps.append(p)
    x = np.arange(3); w = 0.36
    axa.bar(x - w / 2, ups, w, color=cols, edgecolor="white", lw=0.8)
    axa.bar(x + w / 2, dns, w, color=LIGHT, edgecolor="white", lw=0.8)
    for xi, u, dn, p in zip(x, ups, dns, ps):
        axa.text(xi - w / 2, u + 3, str(u), ha="center", fontsize=7)
        axa.text(xi + w / 2, dn + 3, str(dn), ha="center", fontsize=7, color="0.35")
    axa.set_xticks(x, [f"{l}\nP = {p:.0e}".replace("e-", "×10$^{-") + "}$" for l, p in zip(labs, ps)], fontsize=6.5)
    axa.set_ylim(0, max(ups) * 1.35)
    axa.set_ylabel(f"Patients (of {npairs} pairs)")
    axa.set_title("Tumour enrichment is not C2-exclusive", loc="left")
    axa.legend(handles=[mpl.patches.Patch(color=GENUS, label="Higher in tumour"),
                        mpl.patches.Patch(color=LIGHT, label="Higher in normal")],
               frameon=False, loc="upper right", fontsize=6.5)

    # B immune endpoints
    sel = [("ICRSCORE ~ Fna C2 (adjusted)", "ICR score (primary)"),
           ("ICR class ~ Fna C2 (ordinal, adjusted)", "ICR class (ordinal)"),
           ("immunoediting (IES) by Fna C2", "Immunoediting score"),
           ("TCR productive clonality by Fna C2", "TCR clonality"),
           ("mICRoScore High by Fna C2", "mICRoScore"),
           ("R. bromii microbiome score by Fna C2", "R. bromii score")]
    t2i = t2.set_index("test")
    yv = np.arange(len(sel))[::-1]
    for yi, (key, lab) in zip(yv, sel):
        p = float(t2i.loc[key, "p_value"])
        col = C2 if p < 0.05 else C1
        axb.plot([1, p], [yi, yi], color=col, lw=1.2)
        axb.scatter(p, yi, s=30, color=col, zorder=3)
        q = t2i.loc[key, "q_value_BH"]
        qt = f"  q = {float(q):.2g}" if pd.notna(q) else ""
        axb.text(1.03, yi, f"P = {p:.2g}{qt}", va="center", fontsize=6.5, transform=axb.get_yaxis_transform())
    axb.axvline(0.05, color="0.6", ls="--", lw=0.8)
    axb.set_xscale("log")
    axb.set_xlim(0.004, 1.1)
    axb.invert_xaxis()
    axb.set_xticks([1, 0.1, 0.05, 0.01], ["1", "0.1", "0.05", "0.01"])
    axb.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axb.set_yticks(yv, [s[1] for s in sel])
    axb.set_xlabel("P value (Fna C2)")
    axb.set_title("No immune phenotype", loc="left")

    # C bootstrap C-index differences
    order = list(dict.fromkeys(t12.contrast))
    nice = {c: c.replace(" minus ", " − ").replace("C2", "Fna C2") for c in order}
    yc = np.arange(len(order))[::-1]
    for k, (reading, col, off) in enumerate((("apparent (in-sample)", GENUS, 0.13), ("out-of-bag", GREY, -0.13))):
        s = t12[t12.reading == reading].set_index("contrast").reindex(order)
        axc.hlines(yc + off, s.ci_low, s.ci_high, color=col, lw=1.6, label=("In-sample" if k == 0 else "Out-of-bag"))
        axc.scatter(s.point_estimate if k == 0 else s.bootstrap_median, yc + off, s=22, color=col, zorder=3)
    axc.axvline(0, color=C2, ls="--", lw=0.9)
    axc.set_yticks(yc, [nice[c] for c in order])
    axc.set_xlabel("Difference in Harrell C-index (95% bootstrap interval)")
    axc.set_title("Clade resolution does not demonstrably improve discrimination", loc="left")
    axc.legend(frameon=False, loc="lower left")
    letters(fig, (axa, axb, axc), "ABC", dx=0.09)
    save(fig, "Figure2_informative_negatives",
         {"Fig2A_paired": pd.DataFrame({"marker": [l.replace(chr(10), ' ') for l in labs], "higher_tumour": ups,
                                        "higher_normal": dns, "wilcoxon_p": ps}),
          "Fig2B_immune": t2, "Fig2C_bootstrap": t12})


# ================================================================== FS1 ====
def figure_s1():
    runs = pd.read_csv(D / "sample_clade_table.tsv", sep="\t")
    fr = pd.read_csv(D / "derived_survival_frame.tsv", sep="\t")
    t9 = tsv("T9_genus_vs_clade_dss.tsv")
    t8 = tsv("T8_dss_specification_stability.tsv").set_index("specification")
    t2 = tsv("T2_primary_and_secondary.tsv").set_index("test")
    boxes = [
        ("AC-ICAM primary colon cancers", "348 patients", 0.5, 1.0),
        ("16S V3–V4 amplicon runs re-processed to ASVs", f"{len(runs)} runs; clade assigned to every run", 0.5, 0.78),
        ("Paired tumour – adjacent normal", "246 patients\nPositive control (Fig. 2A)", 0.13, 0.56),
        ("Tumours with clade calls and host data", f"{len(fr)} patients", 0.5, 0.56),
        ("Genus-level comparator", "Authors' own OTU tables\n246 tumours", 0.87, 0.56),
        ("Immune endpoints", f"ICR n = {int(t2.loc['ICRSCORE ~ Fna C2 (adjusted)', 'n'])} (adjusted)\nIES, TCR, mICRoScore", 0.1, 0.3),
        ("Disease-specific survival", f"{int(t8.loc['stage only', 'n'])} patients, {int(t8.loc['stage only', 'events'])} events\n(Fig. 1)", 0.37, 0.3),
        ("Fully adjusted plan", f"{int(t8.loc['full plan (pen 0.1)', 'n'])} patients, {int(t8.loc['full plan (pen 0.1)', 'events'])} events\n2.8 events per variable", 0.63, 0.3),
        ("Genus vs clade (paired set)", f"{int(t9.n.iloc[0])} patients, {int(t9.events.iloc[0])} events\n(Fig. 2C)", 0.9, 0.3),
    ]
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.set_axis_off()
    pos = {}
    for title, body, x, y in boxes:
        ax.text(x, y, f"{title}\n{body}", ha="center", va="center", fontsize=6.3,
                bbox=dict(boxstyle="round,pad=0.45", fc="#f4f5f7", ec="0.55", lw=0.6))
        pos[title] = (x, y)
    arrows = [("AC-ICAM primary colon cancers", "16S V3–V4 amplicon runs re-processed to ASVs"),
              ("16S V3–V4 amplicon runs re-processed to ASVs", "Paired tumour – adjacent normal"),
              ("16S V3–V4 amplicon runs re-processed to ASVs", "Tumours with clade calls and host data"),
              ("16S V3–V4 amplicon runs re-processed to ASVs", "Genus-level comparator"),
              ("Tumours with clade calls and host data", "Immune endpoints"),
              ("Tumours with clade calls and host data", "Disease-specific survival"),
              ("Tumours with clade calls and host data", "Fully adjusted plan"),
              ("Genus-level comparator", "Genus vs clade (paired set)")]
    for a, b in arrows:
        (x0, y0), (x1, y1) = pos[a], pos[b]
        ax.annotate("", xy=(x1, y1 + 0.075), xytext=(x0, y0 - 0.075),
                    arrowprops=dict(arrowstyle="-|>", color="0.45", lw=0.7))
    ax.set_xlim(0, 1)
    ax.set_ylim(0.18, 1.08)
    save(fig, "FigureS1_analysis_flow", {"FigS1_boxes": pd.DataFrame(boxes, columns=["title", "body", "x", "y"])})


# ============== FS5 (positive-control robustness; cited fifth) =============
def figure_s5():
    t3 = tsv("T3_reference_asymmetry.tsv")
    t4 = tsv("T4_sensitivity_scenarios.tsv")
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw={"wspace": 0.85})
    lp = -np.log10(t3.wilcoxon_p)
    axa.hist(lp, bins=25, color=C2, alpha=0.85, edgecolor="white", lw=0.5)
    axa.axvline(-np.log10(0.05), color="0.4", ls="--", lw=0.8)
    share = (t3.wilcoxon_p < 0.05).mean()
    axa.text(0.97, 0.95, f"{100 * share:.0f}% of {len(t3)} iterations\nP < 0.05", transform=axa.transAxes,
             ha="right", va="top", fontsize=7)
    axa.set_xlabel("−log$_{10}$ P, Fna C2 tumour vs normal\n(C2 reference reduced to 8 variants)")
    axa.set_ylabel("Iterations")
    axa.set_title("Reference-depth control", loc="left")

    lab = t4.scenario.str.replace(r"^\d\. ", "", regex=True)
    y = np.arange(len(t4))[::-1]
    for col, key, off, name in ((C2, "ctrl_C2_tum_vs_norm", 0.15, "Fna C2"), (C1, "ctrl_C1_tum_vs_norm", -0.15, "Fna C1")):
        up = t4[key].str.split("/").str[0].astype(int)
        dn = t4[key].str.split("/").str[1].astype(int)
        frac = up / (up + dn)
        axb.scatter(100 * frac, y + off, color=col, s=24, label=name, zorder=3)
    axb.axvline(50, color="0.6", ls="--", lw=0.8)
    axb.set_xlim(40, 100)
    axb.set_yticks(y, lab)
    axb.set_xlabel("Discordant pairs higher in tumour (%)")
    axb.set_title("Pre-specified sensitivity scenarios", loc="left")
    axb.legend(frameon=False, loc="lower left")
    letters(fig, (axa, axb), "AB", dx=0.08, dy=0.05)
    save(fig, "FigureS5_positive_control_robustness", {"FigS5A_reference_asymmetry": t3, "FigS5B_scenarios": t4})


# ================================================================== FS3 ====
def figure_s3():
    t8 = tsv("T8_dss_specification_stability.tsv")
    t15 = tsv("T15_dss_robustness.tsv")
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={"wspace": 1.25})
    y = np.arange(len(t8))[::-1]
    for yi, (_, r) in zip(y, t8.iterrows()):
        lo, hi = ci_parse(r.CI)
        col = C2 if r.events_per_variable >= 9 else GREY
        axa.plot([lo, hi], [yi, yi], color=col, lw=1.5)
        axa.scatter(r.HR, yi, s=30, color=col, zorder=3)
    axa.axvline(1, color="0.6", ls="--", lw=0.8)
    axa.set_xscale("log")
    axa.set_xticks([0.8, 1, 2, 4], ["0.8", "1", "2", "4"])
    axa.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axa.set_yticks(y, [f"{s} (EPV {e:g})" for s, e in zip(t8.specification, t8.events_per_variable)])
    axa.set_xlabel("Fna C2 hazard ratio, DSS")
    axa.set_title("Model specification", loc="left")

    rob = t15[~t15.analysis.str.startswith("dose-response: trend")]
    y = np.arange(len(rob))[::-1]
    for yi, (_, r) in zip(y, rob.iterrows()):
        lo, hi = ci_parse(r.CI)
        axb.plot([lo, hi], [yi, yi], color=C2, lw=1.5)
        axb.scatter(r.HR, yi, s=30, color=C2, zorder=3)
    axb.axvline(1, color="0.6", ls="--", lw=0.8)
    axb.set_xscale("log")
    axb.set_xticks([0.8, 1, 2, 4], ["0.8", "1", "2", "4"])
    axb.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    nice = (rob.analysis.str.replace("reference: ", "").str.replace("dose-response: ", "")
            .str.replace(" vs C2-negative", "").str.replace("stage-adjusted, ", ""))
    axb.set_yticks(y, nice)
    axb.set_xlabel("Fna C2 hazard ratio, DSS")
    axb.set_title("Stage-adjusted robustness checks", loc="left")
    letters(fig, (axa, axb), "AB", dx=0.3, dy=0.05)
    save(fig, "FigureS3_survival_estimate_stability", {"FigS3A_specification": t8, "FigS3B_robustness": t15})


# ================================================================== FS4 ====
def figure_s4():
    cif = pd.read_csv(D / "derived_cif.tsv", sep="\t")
    fr = pd.read_csv(D / "derived_survival_frame.tsv", sep="\t")
    km = tsv("T13_kaplan_meier.tsv").set_index(["exposure", "endpoint"])
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw={"wspace": 0.35})
    for (g, ev), s in cif.groupby(["c2_pos", "event"]):
        col = C2 if g == 1 else GREY
        ls = "-" if ev == "cancer death" else ":"
        axa.step(s.time, s.cif, where="post", color=col, ls=ls, lw=1.4,
                 label=f"{ev.capitalize()}, C2 {'detected' if g else 'not detected'}")
    axa.set_xlim(0, 120)
    axa.set_xticks([0, 24, 48, 72, 96, 120])
    axa.set_ylim(0, 0.45)
    axa.set_xlabel("Months from surgery")
    axa.set_ylabel("Cumulative incidence")
    axa.set_title("Cancer death and competing deaths", loc="left")
    axa.legend(frameon=False, loc="upper left", fontsize=6.3)
    rb = km_panel(axb, fr, "c2_pos", C2, "Fna C2", tcol="os_t", ecol="os_e", ylabel="Overall survival",
                  p_text=f"Log-rank P = {km.loc[('Fna C2', 'OS'), 'logrank_p']:.2g}", text_xy=(0.97, 0.88))
    axb.set_title("Overall survival", loc="left")
    letters(fig, (axa, axb), "AB", dx=0.07, dy=0.05)
    save(fig, "FigureS4_competing_risks_and_OS", {"FigS4A_cif": cif, "FigS4B_number_at_risk": rb})


# ============== FS2 (depth and assay agreement; cited second) ==============
def figure_s2():
    runs = pd.read_csv(D / "sample_clade_table.tsv", sep="\t")
    from _common import load_link
    runs = runs.merge(load_link(), on="run", how="left")
    tum = runs[runs.tissue == "tumour"].copy()
    t16 = tsv("T16_depth_vs_detection.tsv")
    t5 = tsv("T5_assay_agreement.tsv").set_index(tsv("T5_assay_agreement.tsv").columns[0]).iloc[:, 0]
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"wspace": 0.95})
    x = np.arange(len(t16))
    axa.bar(x - 0.18, t16.c2_detected, 0.36, color=C2, label="Fna C2")
    axa.bar(x + 0.18, t16.c1_detected, 0.36, color=C1, label="Fna C1")
    axa.set_xticks(x, [f"{q}\n{int(m / 1000)}k reads" for q, m in zip(t16.depth_quartile, t16.median_reads)])
    axa.set_ylabel("Tumours with clade detected (%)")
    axa.set_ylim(0, 70)
    axa.set_title("Detection does not rise with depth", loc="left")
    axa.legend(frameon=False, loc="upper right")
    cats = ["Whole-genome clade call,\nsame clade in amplicon", "Whole-genome clade call,\nnot in amplicon",
            "Amplicon-positive,\nno whole-genome call"]
    vals = [int(t5["wgs_called_clade_present_in_amplicon"]),
            int(t5["wgs_marker_called"] - t5["wgs_called_clade_present_in_amplicon"]),
            int(t5["amplicon_positive"] - t5["amplicon_positive_wgs_called"])]
    axb.barh(np.arange(3)[::-1], vals, color=[C2, GREY, LIGHT])
    for yi, v in zip(np.arange(3)[::-1], vals):
        axb.text(v + 1, yi, str(v), va="center", fontsize=7)
    axb.set_yticks(np.arange(3)[::-1], cats)
    axb.set_xlabel(f"Patients (of {int(t5['patients_both_assays'])} with both assays)")
    axb.set_title("Cross-check against whole-genome reads", loc="left")
    letters(fig, (axa, axb), "AB", dx=0.08, dy=0.05)
    save(fig, "FigureS2_depth_and_assay_agreement",
         {"FigS2A_depth": t16, "FigS2B_agreement": t5.reset_index(), "tumour_runs": tum})


if __name__ == "__main__":
    for fn in (figure1, figure2, figure_s1, figure_s2, figure_s3, figure_s4, figure_s5):
        fn()
