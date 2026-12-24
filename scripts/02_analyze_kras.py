"""Patient-level KRAS analysis. Writes the tables behind Figure 2 to results/."""
import pandas as pd

from kras_cohorts import (LABELS, ROOT, SELECTED, associations, codon_counts, load_samples,
                          populations, to_patients, variant_counts, wilson)

OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
samples = load_samples()
patients = to_patients(samples)
pops = populations(patients)
primary = pops["8 unselected cohorts"]


def frequency(k, n):
    m, lo, hi = wilson(k, n)
    return {"percent": round(m, 1), "ci_low": round(lo, 1), "ci_high": round(hi, 1)}


rows = []
for study, label in LABELS.items():
    s, p = samples[samples.study == study], patients[patients.study == study]
    k = int(p["mut KRAS"].sum())
    rows.append({"study": study, "label": label, "samples": len(s), "patients": s.patient.nunique(),
                 "patients_with_mutation_data": len(p), "kras_mutant": k, **frequency(k, len(p)),
                 "primary_analysis": study not in SELECTED})
pd.DataFrame(rows).to_csv(OUT / "cohorts.csv", index=False)

n_mut, counts = variant_counts(primary)
pd.DataFrame([{"variant": v, "patients": c, **{f"mutant_{a}": b for a, b in frequency(c, n_mut).items()},
               **{f"all_{a}": b for a, b in frequency(c, len(primary)).items()}}
              for v, c in sorted(counts.items(), key=lambda x: (-x[1], x[0]))]).to_csv(OUT / "kras_variants.csv", index=False)
pd.DataFrame([{"codon": v, "patients": c, **{f"mutant_{a}": b for a, b in frequency(c, n_mut).items()},
               **{f"all_{a}": b for a, b in frequency(c, len(primary)).items()}}
              for v, c in codon_counts(primary).items()]).to_csv(OUT / "kras_codons.csv", index=False)

pd.concat([associations(x, patients).assign(population=name) for name, x in pops.items()]).to_csv(
    OUT / "associations.csv", index=False)

subsets = dict(pops)
for study in LABELS:
    if study not in SELECTED:
        subsets["Without " + LABELS[study]] = primary[primary.study != study]
rows = []
for name, x in subsets.items():
    k, c = variant_counts(x)
    rows.append({"population": name, "patients": len(x), "kras_mutant": k, "percent_mutant": round(100 * k / len(x), 1),
                 **{f"{v}_percent_of_mutant": round(100 * c[v] / k, 1) for v in ("G12D", "G13D", "G12V", "G12C", "A146T")}})
pd.DataFrame(rows).to_csv(OUT / "sensitivity.csv", index=False)
print(f"{n_mut} of {len(primary)} patients have a KRAS mutation ({100 * n_mut / len(primary):.1f}%)")
