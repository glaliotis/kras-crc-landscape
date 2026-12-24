"""Download the ten colorectal cancer studies from the public cBioPortal API.

One JSON file per study is written to data/raw/, with only the fields that the
analysis uses. Files that already exist are kept. Seven studies are included in
this repository, so the script fetches the other three (see data/README.md).
Usage: python scripts/01_download_cbioportal.py
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE = "https://www.cbioportal.org"
RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
STUDIES = ["crc_sysucc_2022", "coadread_dfci_2016", "crc_apc_impact_2020", "coadread_tcga",
           "coadread_cass_2020", "coadread_genentech", "coadread_mskcc", "crc_hta8_htan_2024",
           "crc_dd_2022", "coadread_mskresistance_2022"]
GENES = {"KRAS": 3845, "NRAS": 4893, "HRAS": 3265, "BRAF": 673, "APC": 324, "TP53": 7157,
         "PIK3CA": 5290, "SMAD4": 4089, "PTEN": 5728, "AKT1": 207, "AKT2": 208, "AKT3": 10000,
         "STK11": 6794, "KEAP1": 9817}
CLINICAL = ("MSI_STATUS", "MSI_TYPE", "TMB_NONSYNONYMOUS")
PAGE = {"pageSize": 10000000, "pageNumber": 0}


def call(template, path, query=None, body=None):
    """Send one request (GET, or POST when a body is given) and return the JSON answer."""
    url = BASE + template.format(**path) + "?" + urllib.parse.urlencode(query or {})
    data = None if body is None else json.dumps(body).encode()
    headers = {"Accept": "application/json", "Content-Type": "application/json"}
    with urllib.request.urlopen(urllib.request.Request(url, data, headers), timeout=180) as answer:
        result = json.load(answer)
    time.sleep(0.5)
    return result


def pick(records, *fields):
    """Keep only the named fields of each record."""
    return [{f: r[f] for f in fields if f in r} for r in records]


def slim(record):
    """Reduce a study record to the samples, attributes and calls that the analysis reads."""
    return {"study": record["study"],
            "samples": pick(record["samples"], "sampleId", "patientId"),
            "clinical": pick([x for x in record["clinical"] if x["clinicalAttributeId"] in CLINICAL],
                             "sampleId", "clinicalAttributeId", "value"),
            "sequenced": record["sequenced"],
            "mutations": {gene: pick(calls, "sampleId", "mutationType", "proteinChange")
                          for gene, calls in record["mutations"].items()}}


def download(study):
    summary = {"projection": "SUMMARY"}
    out = {"study": study}
    out["samples"] = call("/api/studies/{study_id}/samples", {"study_id": study},
                          {**summary, "pageSize": 100000})
    out["clinical"] = call("/api/studies/{study_id}/clinical-data", {"study_id": study},
                           {"clinicalDataType": "SAMPLE", **summary, "pageSize": 1000000})
    out["sequenced"] = call("/api/sample-lists/{sample_list_id}/sample-ids",
                            {"sample_list_id": study + "_sequenced"})
    out["mutations"] = {}
    for gene, entrez in GENES.items():
        out["mutations"][gene] = call(
            "/api/molecular-profiles/{molecular_profile_id}/mutations/fetch",
            {"molecular_profile_id": study + "_mutations"}, {**summary, **PAGE},
            {"sampleListId": study + "_all", "entrezGeneIds": [entrez]})
    return slim(out)


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    for name in STUDIES:
        target = RAW / f"{name}.json"
        if target.exists():
            continue
        record = download(name)
        target.write_text(json.dumps(record, separators=(",", ":")))
        print(name, len(record["samples"]), "samples,", len(record["mutations"]["KRAS"]), "KRAS mutation calls")
