"""Check genuine Mondrian breakpoint outputs against the public input fixture and the authors' CI table."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "destruct"))
from original_compare import compare_table


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def locate(workflow_root, task):
    folders = list(workflow_root.rglob("call-" + task))
    require(len(folders) == 1, "Expected one execution of " + task)
    execution = folders[0] / "execution"
    require((execution / "rc").read_text().strip() == "0", "Nonzero task exit for " + task)
    return execution


def original_joint(execution, fixture):
    stems = {"breakpoints":"breakpoint_table", "libraries":"breakpoint_library_table", "reads":"breakpoint_read_table"}
    result = {}
    for label, stem in stems.items():
        files = list(execution.glob("*_" + stem + ".csv"))
        require(len(files) == 1, "Missing original " + stem)
        data = compare_table(files[0], fixture / ("SA123_" + stem + ".csv"), label)
        summary = {key: {"rows": data[key]["rows"], "sha256": data[key]["sha256"]} for key in ("original", "deposited")}
        if label == "breakpoints":
            matches = data["by_ordered_breakend_pair"]
            require(matches["original_only_keys"] == matches["deposited_only_keys"] == 0, "Different breakend pairs")
            summary["same_oriented_breakend_pairs"] = matches["shared_keys"]
            summary["changed_fields"] = matches["changed_fields_on_shared_keys"]
            summary["score_differences"] = data["paired_score_differences"]
        elif label == "libraries":
            summary["identical_rows_in_order"] = data["same_rows_in_order"]
        else:
            summary["matching_read_ids_in_source_order"] = data["shared_read_keys_same_order"]
            summary["field_differences"] = data["by_prediction_library_fragment_end"]["changed_fields_on_shared_keys"]
            summary["new_cell_barcode_comments"] = data["comments_with_added_cell_barcode_suffix"]
        result[label] = summary
    return result


def compare_somatic(actual_rows, expected):
    orient = [name + end for end in ("_1", "_2") for name in ("chromosome", "strand", "position")]
    def keyed(rows):
        result = {tuple(row[k] for k in orient):row for row in rows}
        require(len(result) == len(rows), "Repeated oriented breakend")
        return result
    actual, reference = keyed(actual_rows), keyed(table(expected))
    keys = actual.keys() & reference.keys()
    changes = Counter()
    largest = {}
    for key in keys:
        shared = actual[key].keys() & reference[key].keys()
        for label in shared:
            left, right = actual[key][label], reference[key][label]
            if left != right:
                changes[label] += 1
                try:
                    difference = abs(float(left) - float(right))
                except ValueError:
                    continue
                if math.isfinite(difference):
                    largest[label] = max(largest.get(label, 0), difference)
    return {"observed_rows":len(actual), "published_rows":len(reference), "shared_oriented_pairs":len(keys),
            "observed_only_pairs":len(actual.keys()-reference.keys()), "published_only_pairs":len(reference.keys()-actual.keys()),
            "differing_columns_on_shared_pairs":dict(changes), "maximum_numeric_differences":largest,
            "published_sha256":digest(expected)}


def check_vcf(path, index, calls, tabix=None):
    expected = {r["prediction_id"]:r for r in calls}
    observed = Counter()
    chromosome_records = Counter()
    by_contig = {}
    sample = None
    with gzip.open(path,"rt") as stream:
        for line in stream:
            header_contig = re.match(r"##contig=<ID=([^,>]+)", line)
            if header_contig:
                by_contig.setdefault(header_contig.group(1), [])
            if line.startswith("#CHROM"):
                sample = line.split()[-1]
            if line.startswith("#"):
                continue
            line_fields = line.rstrip("\n").split("\t")
            require(len(line_fields)==10, "Unexpected sample columns")
            info = dict(item.split("=",1) for item in line_fields[7].split(";") if "=" in item)
            pred = info["DESTRUCT_ID"]
            source = expected[pred]
            require(info["BREAKPOINT_TYPE"] == source["type"] and int(info["SUPPORT"]) == int(source["num_reads"]),
                    "VCF type or support differs from the call table")
            observed[pred] += 1
            chromosome_records[line_fields[0]] += 1
            by_contig.setdefault(line_fields[0], []).append(line.rstrip("\r\n"))
    require(sample == "SA123","Unexpected fixture sample name")
    require(set(observed) == set(expected), "VCF prediction set differs from the somatic table")
    require(all(observed[k] == (1 if row["type"] in ("duplication","deletion") else 2) for k,row in expected.items()),
            "Unexpected number of VCF records per breakpoint")
    with gzip.open(index,"rb") as stream:
        require(stream.read(4) == b"TBI\x01","Missing tabix index header")
    result = {"records":sum(observed.values()),"unique_predictions":len(observed),"per_contig":dict(chromosome_records),
              "sample":sample,"all_call_support_and_types_match":True,"tabix_index_header_verified":True}
    if tabix:
        counts = {}
        for contig, sequential in by_contig.items():
            indexed = subprocess.check_output([str(tabix), str(path), contig], text=True).splitlines()
            require(indexed == sequential, "Indexed VCF records differ on chromosome " + contig)
            counts[contig] = len(indexed)
        result["indexed_query_counts"] = counts
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for flag in ("metadata","fixture","expected-somatic","out"):
        cli.add_argument("--"+flag,type=Path,required=True)
    cli.add_argument("--tabix", required=True, type=Path, help="Executable tabix for independent indexed retrieval")
    args = cli.parse_args()
    meta = json.loads(args.metadata.read_bytes())
    require(meta["status"] == "Succeeded", "Original WDL did not report success")
    root = Path(meta["workflowRoot"])
    required = ["run_destruct","extract_somatic","destruct_csv_to_vcf","destruct_extract_counts","metadata"]
    tasks = {name:locate(root,name) for name in required}
    outputs = {k.split(".")[-1]:Path(v) for k,v in meta["outputs"].items()}
    require(len(outputs) == 6 and all(p.is_file() and p.stat().st_size > 0 for p in outputs.values()),"Six physical workflow outputs required")
    calls = table(outputs["destruct_outfile"])
    counts_files = list(tasks["destruct_extract_counts"].glob("*.csv.gz"))
    require(len(counts_files) == 1, "Absent count table")
    with gzip.open(counts_files[0],"rt") as stream:
        counts = list(csv.DictReader(stream))
    result = {"source_workflow_status":meta["status"], "successful_physical_tasks":required,
              "returned_files":{k:{"name":p.name,"bytes":p.stat().st_size,"sha256":digest(p)} for k,p in outputs.items()},
              "joint_before_somatic":original_joint(tasks["run_destruct"], args.fixture),
              "somatic_vs_authors_ci":compare_somatic(calls, args.expected_somatic),
              "vcf":check_vcf(outputs["breakpoint_vcf"], outputs["breakpoint_vcf_tbi"], calls, args.tabix),
              "cell_counts":{"rows":len(counts),"unique_cells":len({r["cell_id"] for r in counts}),
                             "sum_read_count":sum(int(r["read_count"]) for r in counts),
                             "table_sha256":digest(counts_files[0]),"schema_sha256":digest(Path(str(counts_files[0])+".yaml"))}}
    with args.out.open("x",encoding="utf-8") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
