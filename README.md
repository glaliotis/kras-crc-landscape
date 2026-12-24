# KRAS mutations and KRAS G12C inhibitors in colorectal cancer: data and analysis code

Data, intermediates and code for Figures 2 and 4 of the review "KRAS Inhibitors in Colorectal Cancer: From Undruggable Target to Clinical Reality" (Laliotis G, Saeed Azhar, Pourbahrighesmat S, Tojjari A, Singhi A, Saeed Anwaar).

## What is here

| Path | Content |
|---|---|
| `data/raw/` | Input data of seven of the ten cBioPortal studies; `data/README.md` gives the terms and publication of each study |
| `intermediates/patients_seven_studies.csv` | One row per patient for these seven studies: microsatellite status, tumor mutational burden and protein changes in 13 genes |
| `intermediates/gene_counts_by_cohort.csv` | Co-occurrence counts of KRAS and each gene for all ten studies |
| `scripts/01_download_cbioportal.py` | Downloads the three studies that are not included here from the public cBioPortal API to `data/raw/` |
| `scripts/kras_cohorts.py` | Shared functions: patient-level tables, confidence intervals, association tests |
| `scripts/02_analyze_kras.py` | Writes the tables in `intermediates/` and `results/` |
| `scripts/03_figure2.py` | Draws Figure 2 |
| `scripts/04_figure4.py` | Draws Figure 4 from the two CSV files in `data/` |
| `data/figure4_response_rates.csv`, `data/figure4_hazard_ratios.csv` | Published clinical values in Figure 4, each with its source |
| `results/` | Aggregate counts and estimates for all ten studies |

## How to run

```
pip install -r requirements.txt
python scripts/01_download_cbioportal.py
python scripts/02_analyze_kras.py
python scripts/03_figure2.py
python scripts/04_figure4.py
```

The first script fetches `crc_sysucc_2022`, `coadread_cass_2020` and `crc_hta8_htan_2024`, which the full analysis and Figure 2 need. Figure 4 does not need the download. The figures use the Liberation Sans font; matplotlib falls back to its default font if it is not installed.

## Methods in brief

The unit of analysis is the patient. Samples of the same patient are combined, and each protein change is counted once. Non-coding and synonymous calls are removed. The primary analysis uses the eight cohorts that were not selected for RAS-pathway alterations (2,641 patients with mutation data, 877 with a KRAS mutation). The studies `coadread_mskresistance_2022` and `crc_dd_2022` were selected for such alterations and are used only in the sensitivity analysis. Associations are tested with Fisher's exact test, Benjamini-Hochberg correction and a Mantel-Haenszel analysis stratified by cohort. A cohort counts as informative for a gene only if at least one mutation of that gene was recorded in it. The full methods are in the Supplementary Methods of the article.

The published results use data retrieved on 24 December 2026. cBioPortal can update a study, so a later download may give slightly different counts.

In the Figure 4 files, an empty confidence interval means that the source did not report one, `NS` means that the median was not stated for the full cohort, and `NR` means not reached.

## Data source and terms

Mutation and clinical data come from [cBioPortal](https://www.cbioportal.org). Unless a study states otherwise, cBioPortal data are available under the [Open Database License (ODbL) 1.0](https://opendatacommons.org/licenses/odbl/1-0/) with attribution to the original studies. Patient-level data are included for the seven studies with stated terms. The other three have no license file in the cBioPortal datahub, so only their aggregate counts are included and the script retrieves the rest from cBioPortal. Please cite cBioPortal (Cerami et al., 2012; Gao et al., 2013; de Bruijn et al., 2023) and the original studies:

`crc_sysucc_2022`, `coadread_dfci_2016`, `crc_apc_impact_2020`, `coadread_tcga`, `coadread_cass_2020`, `coadread_genentech`, `coadread_mskcc`, `crc_hta8_htan_2024`, `crc_dd_2022`, `coadread_mskresistance_2022`

The code is released under the MIT License (see `LICENSE`). The six ODbL studies in `data/raw/`, and the tables in `intermediates/` and `results/`, are shared under ODbL 1.0. TCGA data, including the TCGA rows in `intermediates/`, keep their original terms (see `data/README.md`).
