"""Check the five cBioPortal study uses against original public inputs.

The directory layout, pinned release IDs and source links are in
docs/literature/reference-workflows/CBIOPORTAL.md. Treat --out as private.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile


TOOLS = Path(__file__).resolve().parents[1]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader((s for s in stream if not s.startswith("#")), delimiter="\t"))


def execute(*args):
    subprocess.run([str(arg) for arg in args], check=True)


def python(name, *args):
    execute(sys.executable, "-B", TOOLS / f"cbioportal_{name}.py", *args)


def native(args, op, output, *options):
    execute("java", "-jar", args.jar, "cbioportal", op, *options, "--out", output, "--no-config", "--no-log")
    return output


def retrieve(args, target, study, revision, *options):
    source = args.inputs / target / "source"
    options = [*options, "--source-dir", source] if source.exists() else list(options)
    if not source.exists() and not args.online:
        raise FileNotFoundError(f"Supply {source} or allow --online retrieval of the public DataHub release.")
    return native(args, "retrieve", args.out / target, "--study", study, "--revision", revision, *options)


def p056(args):
    matrix = args.inputs / "data_gene_panel_matrix.txt"
    check(digest(matrix) == "8ee08dc7d0b7ef80ca0cc62942b4cc77b21aae91a99ccc418f38a12238836222",
          "P056 assay panel differs from the HTAN study.")
    summaries = {}
    for label, revision in [("earlier", "7d1c8d0962772850d5aa17afce2905d5d7b16b74"),
                            ("later", "f02402eb22402cd442e8b5f9aabde21d7fd87093")]:
        key = f"P056-{label}"
        data = retrieve(args, key, "crc_hta11_htan_2021", revision, "--profiles", "mutations", "--genes", "CTNNB1")
        prepared = args.out / (key + "-denominator")
        python("p056_polyps", data, matrix, prepared)
        raw = load(prepared / "polyp-mutation-summary.json")
        out = native(args, "mutation-frequency", args.out / (key + "-frequency"), "--study-dir", data,
                     "--profile", "mutations", "--genes", "CTNNB1", "--profiled-samples", prepared / "profiled-samples.tsv")
        row, = table(out / "frequencies.tsv")
        for unit, source_unit in [("samples", "polyps"), ("patients", "people")]:
            check(int(row[f"profiled_{unit}"]) == raw[f"profiled_{source_unit}"], "Assay denominator changed.")
            check(int(row[f"mutated_{unit}"]) == raw[f"CTNNB1_carrier_{source_unit}"], "Mutation numerator changed.")
        check(raw["profiled_polyps"] == 30 and raw["CTNNB1_carrier_polyps"] == 3, "Unexpected polyp counts.")
        summaries[label] = {"revision": revision, "native": row, "raw": raw}
    return summaries


def p133(args):
    revision = "eff4d744859d74bb49ca2a743d3dc711e75294cb"
    study = retrieve(args, "P133", "prad_su2c_2019", revision, "--profiles", "mrna_seq_fpkm_capture,mrna_seq_fpkm_polya",
                     "--genes", "PTGES3")
    prepared = args.out / "P133-prepared"
    workbook = args.inputs / "pnas.1902651116.sd01.xlsx"
    check(digest(workbook) == "567146fc8301f610b0a6f33a393a527612c42849df8e2c33d36b2e0a0d60318e", "Unexpected P133 endpoint workbook.")
    python("p133_prepare", study / "source", workbook, prepared)
    result = native(args, "expression-survival", args.out / "P133-native", "--study-dir", study,
                    "--assays", prepared / "assays.tsv", "--samples", prepared / "index-biopsies.tsv", "--gene", "PTGES3",
                    "--time", "OS_MONTHS", "--event", "OS_STATUS", "--cutpoint-population", "assayed", "--at-cutoff", "low")
    ref = args.out / "P133-survival"
    execute("Rscript", "--vanilla", TOOLS / "cbioportal_p133_survival.R", prepared / "independent-survival-input.tsv", ref)
    summary = args.out / "P133-summary.json"
    python("p133_compare", prepared, result, ref, summary)
    report = load(summary)
    check(report["matched_assignments"] == 99 and report["matched_km_risk_sets"] == 95, "P133 analysis changed.")
    report["revision"] = revision
    return report


def r012(args):
    workbook = args.inputs / "41588_2025_2371_MOESM3_ESM.xlsx"
    check(digest(workbook) == "47e9a7f59f86c223f35a7d19b73dadc45a8898d0dff17d23671d520b7cddfcd6",
          "Unexpected R012 supplementary tables.")
    report = args.out / "R012"
    python("r012_aggregates", workbook, report)
    summary = load(report / "aggregate-comparison.json")
    for key, total, significant in (("1", 4757, 396), ("3", 125, 30)):
        row = summary[key]
        check(row["comparable_rows"] == total and
              row["stratified_bh_below_0.05"] == row["published_fdr_below_0.05"] == significant,
              "R012 aggregate comparison changed.")
    return summary


def published_labels(path):
    member = "mhc_hammer_scripts_data_zenodo/data/tracerx_tcga_loh_repression_annoyn.csv"
    check(digest(path) == "9b8e029810ca10decfdabdf491a018ab4d37b6da33a7e6d656083e6b8f07c2d2", "P143 deposit changed.")
    data = {}
    with zipfile.ZipFile(path) as archive, archive.open(member) as raw:
        for row in csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig", newline="")):
            if row["cohort"] == "tcga_breast" and row["sample_type"] == "tumour":
                label = row["patient"], row["short_histology"]
                check(data.setdefault(row["sample_name"], label) == label, "Discordant published labels.")
    check(len(data) == len({v[0] for v in data.values()}) == 972, "P143 published sample count changed.")
    return data


def receptor_label(er, pr, her2):
    er, pr, her2 = (x.strip().lower() for x in (er, pr, her2))
    if er == "positive":
        return "ER+"
    if er == pr == her2 == "negative":
        return "TNBC"
    if er == "negative" and "positive" in (pr, her2):
        return "ER-"
    return "unknown"


def p143(args):
    labels = published_labels(args.inputs / "mhc_hammer_scripts_data_zenodo.zip")
    revision = "d5f07cdbc33a25089222f91c6ec07a972da783a4"
    clinical = {"revision": revision, "authors": dict(Counter(v[1] for v in labels.values()))}
    ihc = ["ER_STATUS_BY_IHC", "PR_STATUS_BY_IHC", "IHC_HER2"]
    for name, level, attrs, expected in (
            ("brca_tcga", "patient", ihc, (972, 866, 865, 909)),
            ("brca_tcga_pub2015", "sample", ihc, (743, 657, 656, 695)),
            ("brca_tcga_pub", "sample", ["ER_STATUS", "PR_STATUS", "HER2_STATUS"], (735, 680, 662, 699))):
        data = retrieve(args, name, name, revision)
        raw = data / "source"
        samples = {x["SAMPLE_ID"]: x for x in table(raw / "data_clinical_sample.txt")}
        patients = {x["PATIENT_ID"]: x for x in table(raw / "data_clinical_patient.txt")}
        shared = set(labels) & samples.keys()
        selected = args.out / f"{name}-samples.tsv"
        selected.write_text("sample_id\n" + "\n".join(sorted(shared)) + "\n", encoding="utf-8")
        fields = [f"{level}.{x}" for x in attrs]
        result = native(args, "clinical-cohort", args.out / f"{name}-cohort", "--study-dir", data,
                        "--samples", selected, "--group-by", ",".join(fields))
        cohort = table(result / "cohort.tsv")
        check(len(cohort) == len(shared) and {r["sample_id"] for r in cohort} == shared, "Unexpected breast sample set.")
        classified = agree = all_agree = 0
        for row in cohort:
            sid = row["sample_id"]
            sample = samples[sid]
            pid = sample["PATIENT_ID"]
            original = patients[pid] if level == "patient" else sample
            values = [row[f] for f in fields]
            check(row["patient_id"] == pid and values == [original[x] for x in attrs], "Changed receptor attributes.")
            label = receptor_label(*values)
            same = label == labels[sid][1]
            classified += label != "unknown"
            agree += label != "unknown" and same
            all_agree += same
        observed = len(shared), classified, agree, all_agree
        check(observed == expected, f"P143 {name} agreement changed, observed {observed}.")
        clinical[name] = dict(overlap=len(shared), classified=classified, matches=agree, including_unknown=all_agree)
    return clinical


def r018(args):
    data = args.inputs / "data.zip"
    fit = args.inputs / "msk_met_INCOMMON.rds"
    check(digest(data) == "644983554bdb5fae40726a162648b9708293bf39adc90885cf3b3771342f7b96",
          "Unexpected R018 Zenodo input archive.")
    check(digest(fit) == "8f3e225945afde29906f042ec98ee5b463bf18282eb014b90e87bf74986a6170",
          "Unexpected model object. Verify the member in the original results archive.")
    rules = args.out / "purity.tsv"
    rules.write_text("field\toperator\tvalue\nsample.TUMOR_PURITY\tpresent\t\n", encoding="utf-8")
    source = {}
    revisions = {"paper-pinned": "407d7340aeee1bee00eeab729c9df411348cc424",
                 "current": "582e2862e963f6f13840625dfbdaa09e7dcca560"}
    for key, revision in revisions.items():
        study = retrieve(args, "R018-" + key, "msk_met_2021", revision, "--profiles", "mutations")
        source[key] = study / "source"
        native(args, "clinical-cohort", args.out / key, "--study-dir", study, "--mutation-profile", "mutations",
               "--min-mutations", "2", "--filters", rules, "--group-by", "sample.SAMPLE_TYPE",
               "--columns", "sample.ONCOTREE_CODE,patient.OS_MONTHS,patient.OS_STATUS,sample.TUMOR_PURITY")
    execute("Rscript", "--vanilla", TOOLS / "cbioportal_r018_model.R", fit, args.out / "model")
    python("r018_verify", data, source["current"], args.out)
    summary = load(args.out / "verification.json")
    check(summary["archived_INCOMMON"]["input"]["prepared_and_in_model"] == 21937, "Unexpected model overlap.")
    summary["revisions"] = revisions
    return summary


def main():
    operations = {"P056": p056, "P133": p133, "P143": p143, "R012": r012, "R018": r018}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--online", action="store_true", help="Use DataHub if an offline source directory is absent")
    parser.add_argument("--paper", choices=operations, action="append", help="Select once or repeat. Default checks all five.")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python with assertion checks enabled. Remove -O and PYTHONOPTIMIZE.")
    if not args.jar.is_file() or not args.inputs.is_dir():
        raise FileNotFoundError("Check --jar and the original --inputs directory.")
    jobs = list(dict.fromkeys(args.paper or operations))
    if {"P133", "R012"}.intersection(jobs):
        import openpyxl  # Check the workbook reader before producing any results.
    args.out.mkdir(parents=True, exist_ok=False, mode=0o700)
    summary = {}
    for key in jobs:
        print("Checking", key, flush=True)
        summary[key] = operations[key](args)
    (args.out / "comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Completed", len(jobs), "study checks. Inspect comparison.json before using the results.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, ImportError) as exc:
        print("SKIP3 Verify inputs, permissions, Java and R, and install openpyxl if required.", exc, file=sys.stderr)
        sys.exit(3)
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            print("SKIP3 See the missing input or dependency above. Retry in a new directory.", file=sys.stderr)
            sys.exit(3)
        print("FAIL2 Check the tool output and dependency versions. Retry in a new directory.", file=sys.stderr)
        sys.exit(2)
    except (OSError, AssertionError, ValueError, KeyError, zipfile.BadZipFile) as exc:
        print("FAIL2 Check the source releases and formats. Discard partial output and retry.", exc, file=sys.stderr)
        sys.exit(2)
