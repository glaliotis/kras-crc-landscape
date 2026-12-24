# Input data

## Mutation and clinical data (`raw/`)

One JSON file per cBioPortal study, retrieved on 24 December 2026 and reduced to the fields that the analysis reads: sample and patient identifiers, microsatellite status, tumor mutational burden, the list of sequenced samples, and the mutation type and protein change for 14 genes. The identifiers are the public ones used by cBioPortal. Do not attempt to identify participants.

| Study | Publication | Patients with mutation data | In this repository | Terms stated in the cBioPortal datahub |
|---|---|---|---|---|
| `coadread_dfci_2016` | Giannakis et al., Cell Rep 2016 (PMID 27149842) | 619 | Yes | ODbL 1.0 |
| `crc_apc_impact_2020` | Mondaca et al., Gastroenterology 2020 (PMID 32730818) | 471 | Yes | ODbL 1.0 |
| `coadread_genentech` | Seshagiri et al., Nature 2012 (PMID 22895193) | 72 | Yes | ODbL 1.0 |
| `coadread_mskcc` | Brannon et al., Genome Biol 2014 (PMID 25164765) | 69 | Yes | ODbL 1.0 |
| `crc_dd_2022` | Gularte-Merida et al., JCO Precis Oncol 2022 (PMID 35235413) | 47 | Yes | ODbL 1.0 |
| `coadread_mskresistance_2022` | Yaeger et al., Cancer Discov 2022 (PMID 36355783) | 10 | Yes | ODbL 1.0 |
| `coadread_tcga` | The Cancer Genome Atlas, Firehose Legacy (Broad GDAC run of 28 January 2016) | 223 | Yes | Broad Institute GDAC TCGA Analysis Pipeline License; open-access TCGA data |
| `crc_sysucc_2022` | Qi et al., Nat Commun 2022 (PMID 35487942) | 1015 | No | No license file |
| `coadread_cass_2020` | Li et al., Cancer Cell 2020 (PMID 32888432) | 146 | No | No license file |
| `crc_hta8_htan_2024` | Moorman et al., Nature 2025 (PMID 39478232) | 26 | No | No license file |

The last three studies are public on cBioPortal, but their datahub folders contain no license file, so their patient-level data are not redistributed here. `scripts/01_download_cbioportal.py` retrieves them from cBioPortal.

TCGA users are told that the Firehose data are preliminary and should be used with caution.

## Clinical values (`figure4_response_rates.csv`, `figure4_hazard_ratios.csv`)

Published values shown in Figure 4, each with its source.
