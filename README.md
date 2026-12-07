# Clade-resolved-Fusobacterium-in-colon-cancer
Fusobacterium nucleatum* subsp. *animalis* comprises two clades, and only one of them, **Fna C2**, is reported to dominate the colorectal tumour niche. This re-analysis of the AC-ICAM colon cancer cohort asks whether the prognostic association reported for the genus also localises to one clade, and whether clade-resolved detection outperforms the genus-level detection used in practice.

**What the analysis found.** Disease-specific survival tracks Fna C2 and not Fna C1, and the C2 estimate is unchanged when both clades are modelled together. Three pre-specified analyses were negative and limit what that means: tumour enrichment is not clade-exclusive, there is no association with the host immune phenotype (the pre-specified primary endpoint), and clade resolution does not demonstrably improve prognostic discrimination over genus-level detection at these event counts.

`_common.py` | Shared loading, analysis-set construction and Cox helpers |
| `01_fetch_inputs.py` | FigShare OTU tables, SRA run metadata, cBioPortal clinical data |
| `02_extract_genus.R` | Collapses the authors' SILVA tables to genus *Fusobacterium* |
| `03_clade_specificity.py` | T7 (C1 vs C2 Cox models), T8 (specification stability) |
| `04_genus_vs_clade.py` | T9, T9b (genus vs clade, with C-index) |
| `05_cindex_bootstrap.py` | T12 (bootstrap intervals on C-index differences) |
| `06_survival_robustness.py` | T13–T16 (Kaplan–Meier, competing risks, robustness, depth) |
| `07_figures.py` | Figures 1, 2 and S1–S5 from the tables (supplementary figures numbered by citation order) |
| `08_supplementary.py` | Supplementary workbook and per-patient dataset |

## Which estimate to report

The disease-specific survival hazard ratio varies by specification, and `T8` gives the full range. **The manuscript reports the stage-adjusted estimate (2.089), on the grounds that it is the most heavily adjusted model the event count supports.**

The fully adjusted model from the original plan carries 48 events against 17 covariate columns — 2.8 events per variable — and is not stable: it returns 2.645 unpenalised, 1.837 at ridge penalty 0.1 and 1.275 at 0.5. **Do not quote the unpenalised saturated estimate (2.645).** Supplementary Table S13 lists it because the pre-specified plan produced it, and it carries a `caveat` column saying so.

The clade contrast (C2 versus C1) is the one analysis deliberately run in the fully adjusted penalised specification, because that is where the plan pre-specified it.

## Analytical decisions

- **Clade presence** is called at a relative abundance of 0.05% or above (`MINAB` in `_common.py`). Prevalence cuts of 0.01% and 0.10% are pre-specified sensitivity scenarios.
- **Two analysis sets, deliberately.** `clade_host_table()` keeps every tumour with a clade call and host data (288 patients); `tumour_host_table()` additionally requires genus-level data (246 tumours, 226 in the survival model). Scripts 03 and 08 use the first, script 04 the second. Restricting the clade analyses to patients who also have genus data would discard patients for no reason.
- **Rare-level pooling.** Categorical covariate levels with fewer than 10 patients are pooled into `other` before fitting (`design()`), so that a model is not fitted on a level represented by a handful of patients.
- **Clinical data are read as strings** (`dtype=str` in `load_clin()`). Stage, consensus molecular subtype and anatomic location must stay categorical; letting pandas infer types would silently turn stage into a continuous covariate and change every adjusted estimate.
- **Competing risks.** Deaths from causes other than colon cancer are frequent in this cohort, so step 08 estimates cause-specific hazards and a Fine–Gray subdistribution hazard by inverse-probability-of-censoring-weighted Cox regression, and runs other-cause death as a negative control. Deaths of unknown cause are handled three ways, all reported.
- **Discrimination differences** are bootstrapped from a single fixed design matrix, so dummy coding and rare-level pooling are identical in every replicate, and are read both in-sample (the quantity the tables report) and out-of-bag (the honest reading for whether adding clade buys anything).

## Data use

The sequencing and clinical data belong to the original cohort study (PMID 37202560) and are subject to the terms of their respective repositories. Cite the original publication when using them. This package contains code and derived summary tables only.

