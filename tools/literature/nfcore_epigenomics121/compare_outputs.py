#!/usr/bin/env python3
"""Compare outputs produced by direct and packaged original 1.2.1 workflows on identical synthetic inputs."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import re
from pathlib import Path


def file_digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def trace(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    counts = Counter(row["status"] for row in rows)
    unsuccessful = [
        {key: row[key] for key in ("name", "status", "exit")}
        for row in rows if row["status"] != "COMPLETED" or row["exit"] != "0"
    ]
    summary = {
        "tasks_completed": counts["COMPLETED"],
        "tasks_failed": counts["FAILED"],
        "status_counts": dict(counts),
        "tasks": sorted(({key: row[key] for key in ("name", "status", "exit")} for row in rows),
                        key=lambda task: (task["name"], task["status"], task["exit"])),
        "unsuccessful_tasks": unsuccessful,
        "all_tasks_exited_zero_and_completed": bool(rows) and not unsuccessful,
    }
    tasks = Counter((row["name"], row["status"], row["exit"]) for row in rows)
    return summary, tasks


def find_tree(root, resumes):
    choices = [p for p in root.rglob("published") if p.is_dir() and p.parent.name == "workspace" and (p/"bwa").is_dir()]
    if len(choices) != 1:
        raise ValueError("Expected one complete engine publication tree")
    traces = sorted((choices[0].parents[1] / "attempts").glob("*/trace.tsv"))
    expected = [f"{i:06d}" for i in range(1, resumes + 2)]
    if [p.parent.name for p in traces] != expected:
        raise ValueError("The number of complete engine traces must match the declared new run and every resume")
    return choices[0], traces


def paths(root, pattern, in_consensus=False):
    return {p.relative_to(root).as_posix(): p for p in root.rglob(pattern)
            if p.is_file() and (not in_consensus or "consensus" in p.relative_to(root).parts)}


def canonical_rows(path, feature_counts):
    if not feature_counts:
        return [line for line in path.read_bytes().splitlines() if line.strip()]
    lines = [s.split("\t") for s in path.read_text().splitlines() if s and not s.startswith("#")]
    header = lines[0]
    sample_order = sorted(range(6, len(header)), key=lambda i: header[i])
    return [("\t".join([*cells[:6], *(cells[i] for i in sample_order)] )).encode() for cells in lines]


def compare_set(a, b, features=False):
    records = []
    for name in sorted(a.keys() | b.keys()):
        if name not in a or name not in b:
            records.append({"path":name, "all_rows_equal":False, "missing_from":"direct" if name not in a else "packaged"})
            continue
        left, right = canonical_rows(a[name], features), canonical_rows(b[name], features)
        lc, rc = Counter(left), Counter(right)
        records.append({"path":name, "direct_rows":len(left)-int(features), "packaged_rows":len(right)-int(features),
                        "direct_sha256":file_digest(a[name]), "packaged_sha256":file_digest(b[name]),
                        "byte_identical":a[name].read_bytes()==b[name].read_bytes(), "all_rows_equal":lc==rc,
                        "direct_only_rows":sum((lc-rc).values()), "packaged_only_rows":sum((rc-lc).values())})
    return records


def jar_identity(path):
    return {"bytes": path.stat().st_size, "sha256": file_digest(path)}


def staged_design(trace_path, work, name):
    label = f"CHECK_DESIGN ({name})"
    with trace_path.open() as stream:
        task = [row for row in csv.DictReader(stream, delimiter="\t") if row["name"] == label]
    if len(task) != 1:
        raise ValueError(f"Expected exactly one {label} task")
    prefix = task[0]["hash"]
    if not re.fullmatch(r"[0-9a-f]{2}/[0-9a-f]+", prefix):
        raise ValueError(f"Invalid CHECK_DESIGN work hash: {prefix}")
    candidates = list(work.glob(prefix + "*/" + name))
    if len(candidates) != 1 or not candidates[0].is_file():
        raise ValueError(f"Cannot identify the staged input to {label}")
    return candidates[0]


def design_contents(path):
    with path.open(newline="") as stream:
        rows = list(csv.reader(stream))
    header, body = rows[0], rows[1:]
    indexes = [header.index(key) for key in ("fastq_1", "fastq_2")]
    reads = 0
    for row in body:
        if len(row) != len(header):
            raise ValueError("Malformed CHECK_DESIGN input row")
        for i in indexes:
            if row[i]:
                read = Path(row[i])
                row[i] = (read.name, read.stat().st_size, file_digest(read))
                reads += 1
    return rows, reads


def mapped_tasks(summary, tag):
    tasks = summary["tasks"]
    if sum(row["name"] == tag for row in tasks) != 1:
        raise ValueError("CHECK_DESIGN task identity is not unique")
    for row in tasks:
        row["logical_name"] = "CHECK_DESIGN" if row["name"] == tag else row["name"]
    return Counter((row["logical_name"], row["status"], row["exit"]) for row in tasks)


def attempt_evidence(packaged, traces, resumes):
    commands, engines = [], []
    earlier_completed = set()
    expected_names = None
    for index, file in enumerate(traces):
        number = index + 1
        prefix = str(packaged) + (f".resume{index}" if index else "")
        code = int(Path(prefix + ".exit").read_text())
        command = {"attempt": number, "mode": "resume" if index else "fresh", "exit_code": code}
        if index < resumes:
            failure = packaged / "attempts" / f"{number:06d}" / "FAILURE.json"
            if code == 0 or not failure.is_file():
                raise ValueError("An earlier failed normal-entry attempt lacks its terminal failure evidence")
            command["failure_record_sha256"] = file_digest(failure)
        commands.append(command)
        with file.open() as stream:
            tasks = [{k: row[k] for k in ("name", "status", "exit", "hash")}
                     for row in csv.DictReader(stream, delimiter="\t")]
        counts = Counter(r["status"] for r in tasks)
        names = Counter(r["name"] for r in tasks)
        if expected_names is None:
            expected_names = names
        allowed = {"COMPLETED", "CACHED"} if index else {"COMPLETED"}
        wrong = [r for r in tasks if r["status"] not in allowed or r["exit"] != "0"
                 or not re.fullmatch(r"[0-9a-f]{2}/[0-9a-f]+", r["hash"])]
        unmatched = [r for r in tasks if r["status"] == "CACHED" and (r["name"], r["hash"]) not in earlier_completed]
        earlier_completed.update((r["name"], r["hash"]) for r in tasks if r["status"] == "COMPLETED" and r["exit"] == "0")
        engines.append({
            "attempt": number, "status_counts": dict(counts), "tasks": sorted(tasks, key=lambda r: (r["name"], r["hash"])),
            "unmatched_cached_tasks": unmatched, "invalid_tasks": wrong,
            "matched_complete_task_set": bool(tasks) and names == expected_names,
            "all_cached_tasks_match_previously_completed": not unmatched,
        })
    return commands, engines


def control(pipeline, direct, packaged, producer_jar, verifier_jar, resumes, use_final_verification):
    left = direct / "results"
    right, traces = find_tree(packaged, resumes)
    right_trace = traces[0]
    commands, engines = attempt_evidence(packaged, traces, resumes)
    primary = str(packaged) + (f".resume{resumes}" if resumes else "")
    final_verification = str(packaged) + ".final-verify" if use_final_verification else primary + ".verify"
    a, a_status = trace(direct/"trace.tsv")
    b, b_status = trace(right_trace)
    a["exit_code"] = int((direct/"exit-code.txt").read_text())
    b["exit_code"] = commands[-1]["exit_code"]
    b["verify_exit_code"] = int(Path(final_verification + ".exit").read_text())
    b["attempts"] = commands
    b["engine_attempts"] = engines
    b["all_engine_attempts_admitted"] = all(
        r["matched_complete_task_set"] and not r["invalid_tasks"] and r["all_cached_tasks_match_previously_completed"]
        for r in engines
    )
    b["producer_verify_exit_code"] = int(Path(primary + ".verify.exit").read_text())
    a["wall_seconds"] = round((direct/"exit-code.txt").stat().st_mtime - (direct/"params.json").stat().st_mtime, 3)
    b["wall_seconds"] = round(Path(primary + ".exit").stat().st_mtime - (packaged/"request.json").stat().st_mtime, 3)
    b["verification_wall_seconds"] = round(Path(final_verification + ".exit").stat().st_mtime - Path(primary + ".exit").stat().st_mtime, 3)
    peaks = compare_set(paths(left,"*.broadPeak") | paths(left,"*.gappedPeak"), paths(right,"*.broadPeak") | paths(right,"*.gappedPeak"))
    consensus = compare_set(paths(left,"*.bed",True), paths(right,"*.bed",True))
    counts = compare_set(paths(left,"*.featureCounts.txt",True), paths(right,"*.featureCounts.txt",True),True)
    original_name = f"{pipeline}.csv"
    original_sheet = staged_design(direct / "trace.tsv", direct / "work", original_name)
    packaged_sheet = staged_design(right_trace, right.parent / "execution/work", "design.csv")
    original_rows, original_reads = design_contents(original_sheet)
    staged_rows, staged_reads = design_contents(packaged_sheet)
    design = {
        "direct_tag": f"CHECK_DESIGN ({original_name})", "packaged_tag": "CHECK_DESIGN (design.csv)",
        "logical_name": "CHECK_DESIGN", "rows": len(original_rows) - 1, "fastq_files": original_reads,
        "direct_sheet_sha256": file_digest(original_sheet), "packaged_sheet_sha256": file_digest(packaged_sheet),
        "all_fields_and_fastq_bytes_equal": original_rows == staged_rows and 0 < original_reads == staged_reads,
    }
    direct_tasks = mapped_tasks(a, design["direct_tag"])
    packaged_tasks = mapped_tasks(b, design["packaged_tag"])
    values = {
        "raw_task_names_statuses_exits_equal": a_status == b_status,
        "all_design_fields_and_fastq_bytes_equal": design["all_fields_and_fastq_bytes_equal"],
        "all_task_names_statuses_exits_equal": design["all_fields_and_fastq_bytes_equal"] and direct_tasks == packaged_tasks,
        "direct_only_tasks": sorted((a_status - b_status).elements()),
        "packaged_only_tasks": sorted((b_status - a_status).elements()),
    }
    for key, records in [("peak",peaks),("consensus",consensus),("feature_counts",counts)]:
        values[key+"_files"] = len(records)
        values[key+"_rows"] = sum(r.get("direct_rows",0) for r in records)
        values["all_"+key+"_rows_equal"] = bool(records) and all(r["all_rows_equal"] for r in records)
    return {"pipeline":"nf-core/"+pipeline,"version":"1.2.1","layout":"single" if pipeline=="chipseq" else "paired",
            "peak_mode":"broad","direct":a,"packaged":b,"comparison":values,
            "packaged_jars":{"producer":producer_jar,"verifier":verifier_jar},"design_mapping":design,
            "files":{"peaks":peaks,"consensus_bed":consensus,"feature_counts":counts},
            "warnings":["Synthetic libraries and reference. Study raw-data reproduction remains separate.",
                        "FeatureCounts comparison ignores the command-path comment and aligns sample columns by name."]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--control",nargs=3,action="append",metavar=("PIPELINE","DIRECT","PACKAGED"),default=[])
    parser.add_argument("--producer-jar", nargs=2, action="append", default=[],
                        metavar=("PIPELINE", "JAR"), help="Override the producer JAR if an assay used a different producer from --jar.")
    parser.add_argument("--resume-count", action="append", nargs=2, default=[], metavar=("PIPELINE", "N"),
                        help="Include all saved attempts from N immutable resumes for a single pipeline.")
    parser.add_argument("--final-verification", action="store_true",
                        help="Read .final-verify.exit for a later verification with --jar, preserving the producer's original verify exit.")
    a = parser.parse_args()
    required = {"chipseq", "atacseq"}
    declared = [name for name, _, _ in a.control]
    errors = []
    if Counter(declared) != Counter(required):
        errors.append("Supply exactly one chipseq and one atacseq --control, with no other releases.")
    overrides = {}
    for name, path in a.producer_jar:
        if name not in required or name in overrides:
            errors.append("Each --producer-jar must identify a unique supported pipeline.")
        overrides[name] = Path(path)
    resumes = {}
    for name, text in a.resume_count:
        if name not in required or name in resumes or not re.fullmatch("[1-9][0-9]*", text):
            errors.append("Each --resume-count must identify a unique supported pipeline and positive count.")
        else:
            resumes[name] = int(text)
    verifier = jar_identity(a.jar)
    controls = []
    if not errors:
        for name, direct, packaged in a.control:
            try:
                producer = jar_identity(overrides[name]) if name in overrides else verifier
                controls.append(control(name, Path(direct), Path(packaged), producer, verifier,
                                        resumes.get(name, 0), a.final_verification))
            except (OSError, ValueError, IndexError, KeyError) as exc:
                errors.append(f"{name} comparison incomplete: {exc}")
    report={"schema_version":1,
            "inputs":"Deterministically generated artificial chromosome and 550 loci with explicit replicate variability. ChIP used every first mate; ATAC used every matched pair.",
            "execution":{"nextflow":"21.04.1","task_cpus":2,"executor_cpus":12,"executor_memory_bytes":34359738368,
                         "effective_genome_size":3500000,"summary":"Wall times are observed run-directory timestamps during concurrent controls on a shared host."},
            "jar":verifier,"controls":controls,"errors":errors}
    for record in controls:
        direct, packaged, values = record["direct"], record["packaged"], record["comparison"]
        passed = (
            direct["exit_code"] == packaged["exit_code"] == packaged["verify_exit_code"] == packaged["producer_verify_exit_code"] == 0
            and packaged["all_engine_attempts_admitted"]
            and direct["all_tasks_exited_zero_and_completed"] and packaged["all_tasks_exited_zero_and_completed"]
            and all(v for key, v in values.items() if key.startswith("all_"))
            and all(values[key + "_rows"] > 0 for key in ("peak", "consensus", "feature_counts"))
        )
        if not passed:
            errors.append(record["pipeline"] + " failed a trace, return-code, or complete output comparison. See control details.")
    report["passed"] = len(controls) == len(required) and not errors
    with a.out.open("x") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
    raise SystemExit(0 if report["passed"] else 2)


if __name__=="__main__":
    main()
