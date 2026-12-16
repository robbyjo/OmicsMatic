"""Recover Li et al. Extended Data Fig. 10a from public SU2C and Abida files."""
import argparse
import csv
import hashlib
import json
import statistics
from collections import Counter
from pathlib import Path

from openpyxl import load_workbook

STUDY = "prad_su2c_2019"
INDEX_DIGEST = "567146fc8301f610b0a6f33a393a527612c42849df8e2c33d36b2e0a0d60318e"
ASSAYS = ("capture", "polya")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def clinical(path, key):
    with path.open(encoding="utf-8-sig") as stream:
        result = {}
        for row in csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t"):
            if row[key] in result:
                raise ValueError(f"Duplicate {key} in {path.name}")
            result[row[key]] = row
        return result


def save_tsv(path, columns, rows):
    with path.open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def first_line(workbook):
    if digest(workbook) != INDEX_DIGEST:
        raise ValueError("Abida Supplementary Dataset 1 digest mismatch")
    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        source = book["Sheet2"].values
        assert tuple(next(source))[:4] == ("Subject ID", "Sample ID", "Death status", "OS from first-line ARSI start")
        rows = {str(sample): (str(patient), float(time), int(death)) for patient, sample, death, time, *_ in source}
    finally:
        book.close()
    assert len(rows) == len(set(value[0] for value in rows.values())) == 128
    return rows


def expression(folder, assay, known_samples):
    target = "data_mrna_seq_fpkm_" + assay + ".txt"
    path, = (p for p in folder.iterdir() if p.name.lower() == target)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        records = [r for r in reader if r["Hugo_Symbol"] == "PTGES3"]
    if len(records) != 1:
        raise ValueError(f"Expected one PTGES3 record in {path.name}")
    return {key: float(value) for key, value in records[0].items()
            if key in known_samples and value not in ("", "NA", "NaN")}


def prepare(data, workbook, output):
    output.mkdir(parents=True, exist_ok=False)
    patients = clinical(data / "data_clinical_patient.txt", "PATIENT_ID")
    samples = clinical(data / "data_clinical_sample.txt", "SAMPLE_ID")
    index = first_line(workbook)
    errors = []
    for sample, (patient, time, event) in index.items():
        assert samples[sample]["PATIENT_ID"] == patient
        record = patients[patient]
        assert record["OS_STATUS"] == ("1:DECEASED" if event else "0:LIVING")
        errors.append(abs(float(record["OS_MONTHS"]) - time))
    assert max(errors) < 5e-9
    assert {p for p, r in patients.items() if r["OS_STATUS"]} == {r[0] for r in index.values()}

    values = {a: expression(data, a, samples) for a in ASSAYS}
    eligible = sorted(index.keys() & set.union(*(set(v) for v in values.values())))
    def cuts(group):
        return {a: statistics.quantiles([v for k, v in m.items() if k in group], n=4, method="inclusive")[0]
                for a, m in values.items()}
    cutoffs = cuts(samples.keys())
    selected_cutoffs = cuts(eligible)
    results = []
    selected_groups = Counter()
    for sample in eligible:
        assay = next(a for a in ASSAYS if sample in values[a])
        patient, time, event = index[sample]
        value = values[assay][sample]
        group = "high" if value > cutoffs[assay] else "low"
        selected_groups["high" if value > selected_cutoffs[assay] else "low"] += 1
        results.append((sample, patient, assay, value, group, time, event))
    counts = Counter(r[4] for r in results)
    assert counts == {"low": 20, "high": 79}
    assert selected_groups == {"low": 23, "high": 76}
    save_tsv(output / "index-biopsies.tsv", ["sample_id"], [(sample,) for sample in sorted(index)])
    save_tsv(output / "assays.tsv", ["assay", "profile"], [(a, "mrna_seq_fpkm_" + a) for a in ASSAYS])
    save_tsv(output / "source-outcomes.tsv", ["SAMPLE_ID", "OS_MONTHS", "OS_STATUS"],
             [(sample, index[sample][1], index[sample][2]) for sample in sorted(index)])
    save_tsv(output / "independent-survival-input.tsv",
             ["sample_id", "patient_id", "assay", "fpkm", "group", "months", "event"], results)
    audit = {
        "public_study": STUDY, "study_patients": len(patients), "study_biopsies": len(samples),
        "index_biopsies": len(index), "biopsies_with_expression": len(eligible),
        "max_absolute_portal_time_difference_months": max(errors), "status_agreement": len(errors),
        "assayed_quartiles": cutoffs, "index_biopsy_quartiles": selected_cutoffs,
        "assayed": {a: len(v) for a, v in values.items()},
        "eligible_before_preference": {a: len(v.keys() & set(eligible)) for a, v in values.items()},
        "eligible_assay_overlap": len(set(eligible) & values["capture"].keys() & values["polya"].keys()),
        "chosen_assay": dict(Counter(r[2] for r in results)), "group_n": dict(counts),
        "group_events": {g: sum(r[6] for r in results if r[4] == g) for g in ("low", "high")},
        "alternative_index_only_cutoff_group_n": dict(selected_groups),
    }
    (output / "input-audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study_files", type=Path)
    parser.add_argument("abida_workbook", type=Path)
    parser.add_argument("new_output", type=Path)
    args = parser.parse_args()
    prepare(args.study_files, args.abida_workbook, args.new_output)
