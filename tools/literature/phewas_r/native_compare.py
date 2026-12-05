"""Compare packaged PheWAS mapping, row by row, with all eight source R release controls."""
import argparse
import csv
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import subprocess

import yaml


def file_sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.reader(f, delimiter="\t")


def paired(expected, actual):
    a, b = table(expected), table(actual)
    if next(a) != ["input_row", "phecode"] or next(b) != ["input_row", "phecode"]:
        raise ValueError("Expected input_row and phecode columns")
    sha = hashlib.sha256()
    n, empty, ids, phenotypes, empty_ids = 0, 0, set(), set(), set()
    for n, (left, right) in enumerate(zip_longest(a, b), 1):
        if left != right or len(left) != 2:
            raise ValueError(f"Ordered original and packaged values differ at data row {n} in {actual}")
        ids.add(left[0])
        phenotypes.add(left[1])
        empty += left[1] == ""
        if left[1] == "":
            empty_ids.add(left[0])
        sha.update(("\t".join(left) + "\n").encode("utf-8"))
    return n, ids, phenotypes, empty, empty_ids, sha.hexdigest()


def verify(jar, jar_sha256, export, historical, original, reference_receipt, work, output):
    if file_sha(jar) != jar_sha256:
        raise ValueError("Packaged JAR digest differs")
    published = json.loads(historical.read_text())
    current = json.loads(original.read_text())
    if any(current[key] != published[key] for key in ("commit", "release", "source_files", "rollup_rows", "cases")):
        raise ValueError("Fresh original R comparison disagrees with the retained release benchmark")
    objects = json.loads(reference_receipt.read_text())["files"]
    if len(objects) != 3 or any(not obj["full_generation_readback"] or
            published["source_files"][obj["file"]]["sha256"] != obj["sha256"] for obj in objects):
        raise ValueError("Unverified original R data reference")
    manifest = json.loads((export/"reference-export.json").read_text())
    if manifest["commit"] != published["commit"] or len(manifest["tables"]) != 3:
        raise ValueError("Unexpected canonical reference export")
    for name, spec in manifest["tables"].items():
        if file_sha(export/name) != spec["sha256"]:
            raise ValueError("Exported map digest differs: " + name)
    work.mkdir(parents=True, exist_ok=False)
    report = {"release": published["release"], "commit": published["commit"], "jar_sha256": jar_sha256,
              "upstream_function_sha256": published["source_files"]["R/mapCodesToPhecodes.R"]["sha256"],
              "source_references": [{"file": obj["file"], "generation": obj["generation"], "sha256": obj["sha256"]}
                                    for obj in objects], "exported_tables": manifest["tables"],
              "original_R": current["r_version"], "dplyr": current["dplyr"], "cases": {},
              "hierarchy_coverage": {}}
    for vocab, case_name in [("clinical", "clinical_modification"), ("international", "international_icd10")]:
        ref = published["cases"][case_name]
        path = export/"inputs"/(vocab + ".tsv")
        inputs = table(path)
        if next(inputs) != ["vocabulary_id", "code", "input_row"]:
            raise ValueError("Unexpected source input columns")
        inputs = list(inputs)
        expected_count = ref["distinct_vocabulary_code_pairs"] + 1
        if (len(inputs) != expected_count or [r[2] for r in inputs] != list(map(str, range(1, expected_count+1))) or
                inputs[-1][:2] != ["UnmappedVocabulary", "not-a-diagnosis-code"]):
            raise ValueError("Benchmark must cover all source vocabulary/code pairs and one unmatched sentinel")
        configurations, coverages, direct_empty = {}, {}, set()
        for roll in (False, True):
            for distinct in (True, False):
                key = ("rollup" if roll else "direct") + ("_distinct" if distinct else "_with_multiplicity")
                out = work/(vocab + "-" + key)
                cmd = ["java", "-Xmx512m", "-jar", str(jar.resolve()), "phewas", "map-codes",
                       "--input", str(path.resolve()), "--reference", str(export.resolve()), "--vocabulary", vocab,
                       "--rollup", str(roll).lower(), "--distinct", str(distinct).lower(), "--out", str(out.resolve())]
                with (work/(out.name + ".log")).open("xb") as log:
                    subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
                n, ids, codes, empty, empty_ids, sha = paired(export/"expected"/(out.name + ".tsv"), out/"results/mapped.tsv")
                previous = ref["results"][key]
                if (n != previous["output_rows"] or len(codes) != previous["distinct_phecodes"] or
                        sha != previous["ordered_input_row_phecode_sha256"]):
                    raise ValueError("Historical ordered value digest or counts differ: " + out.name)
                unmap = list(table(out/"results/unmapped.tsv"))
                if unmap != [["vocabulary_id", "code", "input_rows"], inputs[-1][:2] + ["1"]]:
                    raise ValueError("Unmapped source row diagnostics differ: " + out.name)
                metadata = yaml.safe_load((out/"manifest.yaml").read_text())
                expected_empty = 139 if vocab == "international" else 0
                skipped = expected_empty if roll else 0
                if (int(metadata["unmatched_rollup_mappings"]) != skipped or int(metadata["unmapped_input_rows"]) != 1 or
                        int(metadata["input_rows"]) != expected_count or int(metadata["output_rows"]) != n or
                        int(metadata["empty_direct_phecodes"]) != expected_empty or empty != expected_empty-skipped):
                    raise ValueError("Run manifest does not describe the observed mappings: " + out.name)
                warnings = (out/"WARNINGS.md").read_text()
                if (metadata["analysis_status"] != "completed-with-warnings" or
                        ("literal empty phecode" in warnings) != (expected_empty > 0) or
                        ("no hierarchy entry" in warnings) != (skipped > 0)):
                    raise ValueError("Expected warnings are missing or inaccurate: " + out.name)
                configurations[key] = dict(previous, ordered_output_equal=True, unmapped_rows=1,
                                           unmapped_counts_equal=True, unmatched_rollup_mappings=skipped,
                                           empty_phecodes_in_output=empty, warnings_verified=True)
                if distinct:
                    coverages[roll] = ids
                    if not roll:
                        direct_empty = empty_ids
        lost = len(coverages[False] - coverages[True])
        if (lost != (105 if vocab == "international" else 0) or len(direct_empty) != expected_empty or
                coverages[False] - coverages[True] != direct_empty - coverages[True]):
            raise ValueError("Unexpected number of diagnoses losing all mapped output")
        report["cases"][case_name] = configurations
        report["hierarchy_coverage"][case_name] = {
            "mapped_input_rows_before_rollup": len(coverages[False]), "mapped_input_rows_after_rollup": len(coverages[True]),
            "input_codes_with_empty_direct_phecode": len(direct_empty), "input_codes_losing_all_output": lost,
            "input_codes_with_empty_direct_phecode_retaining_another_target": len(direct_empty & coverages[True]),
            "sentinel_unmapped_input_rows": 1}
    if file_sha(jar) != jar_sha256:
        raise ValueError("Packaged JAR changed during qualification")
    report["all_eight_original_ordered_outputs_equal"] = True
    report["scope"] = "All distinct released diagnosis codes and a deliberately unmapped code. No participant records."
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "export", "historical", "original", "reference-receipt", "work", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    verify(**vars(p.parse_args()))
