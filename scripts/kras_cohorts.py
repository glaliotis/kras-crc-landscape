"""Shared functions: load the cohorts, build patient-level tables, run the tests."""
import collections
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint

ROOT = Path(__file__).resolve().parents[1]
LABELS = {"crc_sysucc_2022": "SYSUCC 2022", "coadread_dfci_2016": "DFCI 2016",
          "crc_apc_impact_2020": "MSK 2020", "coadread_tcga": "TCGA (Firehose Legacy)",
          "coadread_cass_2020": "CAS 2020", "coadread_genentech": "Genentech 2012",
          "coadread_mskcc": "MSK 2014", "crc_hta8_htan_2024": "HTAN-MSK 2025",
          "crc_dd_2022": "MSK RAS/BRAF dual 2022", "coadread_mskresistance_2022": "MSK resistance 2022"}
# Assembled because of RAS-pathway alterations; used only in the sensitivity analysis.
SELECTED = {"crc_dd_2022", "coadread_mskresistance_2022"}
# No license file in the cBioPortal datahub; patient-level data are not stored in this repository.
NOT_SHARED = {"crc_sysucc_2022", "coadread_cass_2020", "crc_hta8_htan_2024"}
NONCODING = {"Silent", "Intron", "3'UTR", "5'UTR", "RNA", "IGR", "5'Flank"}
GENES = ["KRAS", "NRAS", "BRAF", "APC", "TP53", "PIK3CA", "SMAD4", "PTEN", "AKT1", "AKT2", "AKT3",
         "STK11", "KEAP1"]
PARTNERS = ["APC", "TP53", "PIK3CA", "SMAD4", "PTEN", "AKT1", "AKT2", "AKT3", "STK11", "KEAP1",
            "BRAF V600E", "NRAS"]
MSI = {"MSS": "MSS", "Stable": "MSS", "MSI": "MSI-H", "MSI-high": "MSI-H", "Instable": "MSI-H"}
CODONS = (12, 13, 61, 117, 146)


def load_samples():
    """One row per sample, with the list of coding protein changes for each gene."""
    rows = []
    for study in LABELS:
        d = json.loads((ROOT / "data" / "raw" / f"{study}.json").read_text())
        sequenced = set(d["sequenced"])
        clinical = collections.defaultdict(dict)
        for x in d["clinical"]:
            clinical[x["sampleId"]][x["clinicalAttributeId"]] = x["value"]
        changes = collections.defaultdict(lambda: collections.defaultdict(list))
        for gene, calls in d["mutations"].items():
            for m in calls:
                if m["mutationType"] not in NONCODING:
                    changes[m["sampleId"]][gene].append(m.get("proteinChange"))
        for x in d["samples"]:
            c = clinical[x["sampleId"]]
            row = {"study": study, "sample": x["sampleId"], "patient": x["patientId"],
                   "sequenced": x["sampleId"] in sequenced,
                   "msi": MSI.get(c.get("MSI_STATUS") or c.get("MSI_TYPE")),
                   "tmb": float(c.get("TMB_NONSYNONYMOUS", "nan"))}
            row.update({g: changes[x["sampleId"]][g] for g in GENES})
            rows.append(row)
    return pd.DataFrame(rows)


def to_patients(samples):
    """Combine the sequenced samples of each patient; each protein change counts once."""
    rows = []
    for _, x in samples[samples.sequenced].groupby(["study", "patient"], sort=True):
        row = x.iloc[0].copy()
        for g in GENES:
            row[g] = sorted({str(v) for changes in x[g] for v in changes})
            row["mut " + g] = len(row[g]) > 0
        row["mut BRAF V600E"] = "V600E" in row["BRAF"]
        rows.append(row)
    return pd.DataFrame(rows).reset_index(drop=True)


def populations(patients):
    primary = patients[~patients.study.isin(SELECTED)]
    every = (patients.assign(late=patients.study.isin(SELECTED)).sort_values("late", kind="stable")
             .drop_duplicates("patient").drop(columns="late"))
    mss = primary[primary.msi == "MSS"]
    return {"8 unselected cohorts": primary, "MSS and TMB <10 mutations/Mb": mss[mss.tmb < 10],
            "All MSS": mss, "MSI-H": primary[primary.msi == "MSI-H"], "All 10 cohorts": every}


def wilson(k, n):
    lo, hi = proportion_confint(k, n, method="wilson")
    return 100 * k / n, 100 * lo, 100 * hi


def codon(change):
    m = re.match(r"[A-Z](\d+)", change)
    return int(m[1]) if m else None


def variant_counts(df):
    k = df[df["mut KRAS"]]
    return len(k), collections.Counter(v for changes in k.KRAS for v in changes)


def codon_counts(df):
    k = df[df["mut KRAS"]].KRAS
    out = {f"Codon {c}": int(k.apply(lambda l: any(codon(v) == c for v in l)).sum()) for c in (12, 13, 146, 61, 117)}
    out["Other codon only"] = int(k.apply(lambda l: not any(codon(v) in CODONS for v in l)).sum())
    return out


def table(x, gene):
    a, b = x["mut KRAS"], x["mut " + gene]
    return np.array([[(a & b).sum(), (a & ~b).sum()], [(~a & b).sum(), (~a & ~b).sum()]])


def associations(df, patients):
    """Fisher and cohort-stratified Mantel-Haenszel tests of each gene with KRAS.

    A cohort is informative for a gene only if at least one mutation of that gene was recorded in it.
    """
    rows = []
    for gene in PARTNERS:
        if gene == "BRAF V600E":
            informative = set(patients.study)
        else:
            informative = {s for s, y in patients.groupby("study") if y["mut " + gene].any()}
        x = df[df.study.isin(informative)]
        t = table(x, gene)
        c = t + 0.5 if (t == 0).any() else t
        log2_or = np.log2(c[0, 0] * c[1, 1] / c[0, 1] / c[1, 0])
        se = np.sqrt((1 / c).sum()) / np.log(2)
        strata = [table(y, gene).astype(float) for _, y in x.groupby("study")]
        strata = [q for q in strata if q.sum(0).min() > 0 and q.sum(1).min() > 0]
        mh = mh_lo = mh_hi = mh_p = np.nan
        try:
            s = StratifiedTable(strata)
            mh, mh_p = s.oddsratio_pooled, s.test_null_odds(True).pvalue
            mh_lo, mh_hi = s.oddsratio_pooled_confint()
        except Exception:  # no informative stratum: the stratified estimate is not estimable
            pass
        rows.append({"gene": gene, "cohorts": x.study.nunique(), "patients": int(t.sum()),
                     "both_mutated": t[0, 0], "kras_only": t[0, 1], "gene_only": t[1, 0], "neither": t[1, 1],
                     "log2_or": log2_or, "ci_low": log2_or - 1.96 * se, "ci_high": log2_or + 1.96 * se,
                     "fisher_p": stats.fisher_exact(t)[1], "mh_or": mh, "mh_ci_low": mh_lo,
                     "mh_ci_high": mh_hi, "mh_p": mh_p})
    out = pd.DataFrame(rows)
    out["q"] = multipletests(out.fisher_p, method="fdr_bh")[1]
    ok = out.mh_p.notna()
    out.loc[ok, "mh_q"] = multipletests(out.mh_p[ok], method="fdr_bh")[1]
    return out
