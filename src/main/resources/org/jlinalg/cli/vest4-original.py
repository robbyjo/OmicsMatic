"""Run the local OpenCRAVAT release and preserve the VEST4 transcript records."""
import collections
import csv
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import signal
import sqlite3
import subprocess
import sys


class Unavailable(Exception):
    pass


SOURCE = {
    "annotators/vest/vest.py": "2d2d2c62b46ebbfa2ab46978f4e85499f188c44ec711285ee6f9e67ceb5e4e34",
    "annotators/vest/vest.yml": "4c065e862dffa4b17f177ce922da7e416469c2896925ce7a959837352ad78d70",
    "mappers/hg38/hg38.py": "4518a9b481952767f7d22cac5a7859934bd780994bba56c0d0a00fffd765f70f",
    "wgs/hg38wgs/hg38wgs.py": "c2b2480c623b309298eebf7dca8b098196c15d38e0953d9f62dc457fce2f92fe",
}
DATA = {"annotators/vest/data/vest.sqlite": 9748271104,
        "mappers/hg38/data/gene_47_10000.sqlite": 533897216,
        "wgs/hg38wgs/data/hg38.2bit": 835393456}
ID = ["query_row", "alt_index", "id", "chrom", "pos", "ref", "alt"]
LOCATION = ["mapped_chrom", "mapped_pos", "mapped_ref", "mapped_alt"]


def validate(modules):
    try:
        version = importlib.metadata.version("open-cravat")
    except importlib.metadata.PackageNotFoundError as error:
        raise Unavailable("Install OpenCRAVAT 3.2.4 into the supplied Python environment") from error
    if version != "3.2.4":
        raise Unavailable("Restore OpenCRAVAT 3.2.4; detected " + version)
    for name, expected in SOURCE.items():
        path = modules / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise Unavailable("Restore the qualified OpenCRAVAT module " + name)
    for name, size in DATA.items():
        path = modules / name
        if not path.is_file() or path.stat().st_size != size:
            raise Unavailable("Restore the complete original data file " + name)
    try:
        import twobitreader
    except ImportError as error:
        raise Unavailable("Restore the OpenCRAVAT twobitreader dependency") from error
    return twobitreader.TwoBitFile(str(modules / "wgs/hg38wgs/data/hg38.2bit"))


def run_framework(original, modules, assembly, cores, seconds):
    # v3.2.4 posts job metadata even with save_metrics false. An unrecognized
    # URL scheme keeps requests local, including its retry cache.
    usage = original / "usage-local"
    usage.mkdir()
    conf = original / "local-system.json"
    conf.write_text(json.dumps(dict(modules_dir=str(modules), work_dir=str(original),
        metrics_url="disabled://local-only", store_url="disabled://local-only",
        publish_url="disabled://local-only", metrics_dir=str(usage), save_metrics=False)))
    env = dict(os.environ, OPENCRAVAT_MD=str(modules), OPENCRAVAT_SYSTEM_CONF_PATH=str(conf))
    exe = Path(sys.executable).parent / ("oc.exe" if os.name == "nt" else "oc")
    if not exe.is_file():
        raise Unavailable("Restore the oc entry point alongside the supplied Python executable")
    cmd = [str(exe), "run", str(original / "variants.vcf"), "--md", str(modules),
           "-m", "hg38", "-a", "vest", "-l", assembly, "--endat", "aggregator",
           "--mp", str(cores), "--keep-status", "-n", "result", "-d", str(original)]
    with (original / "console.log").open("w") as log:
        process = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT,
                                   start_new_session=os.name != "nt")
        try:
            code = process.wait(timeout=seconds)
        except subprocess.TimeoutExpired:
            if os.name == "nt":
                process.kill()
            else:
                os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            raise ValueError("OpenCRAVAT exceeded --timeout-seconds; increase it or split the input")
    if code:
        raise ValueError(f"OpenCRAVAT exited {code}; verify the installed converters, mapper and VEST database")
    status = json.loads((original / "result.status.json").read_text())
    if status["status"] != "Finished" or status["open_cravat_version"] != "3.2.4":
        raise ValueError("OpenCRAVAT did not finish successfully with the qualified framework")
    return status


def original_records(database):
    fields = """m.base__tags AS tag, v.base__chrom AS chrom, v.base__pos AS pos, v.base__ref_base AS ref,
        v.base__alt_base AS alt, v.base__transcript AS primary_tx, v.vest__transcript AS tx,
        v.vest__score AS score, v.vest__pval AS pval, v.vest__bp4_benign AS bp4,
        v.vest__pp3_pathogenic AS pp3, v.vest__all AS all_tx"""
    db = sqlite3.connect(database.as_uri() + "?mode=ro", uri=True)
    try:
        db.row_factory = sqlite3.Row
        results = {}
        for row in db.execute("SELECT DISTINCT " + fields + " FROM mapping m JOIN variant v ON m.base__uid=v.base__uid"):
            if row["tag"] in results:
                raise ValueError("Ambiguous upstream input tag")
            results[row["tag"]] = row
        return results
    finally:
        db.close()


def probability(value):
    if not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError("Invalid probability in original VEST output")


def export(work, inputs, records, genome):
    counts = collections.Counter()
    with (work / "annotations.tsv").open("w", newline="") as a, (work / "transcripts.tsv").open("w", newline="") as t:
        ann, tx = [csv.writer(f, delimiter="\t", lineterminator="\n") for f in (a, t)]
        ann.writerow(ID + LOCATION + ["mapper_transcript", "score_transcript", "score", "pval", "bp4_benign", "pp3_pathogenic", "status"])
        tx.writerow(ID + LOCATION + ["transcript", "score", "pval", "bp4_benign", "pp3_pathogenic", "selected"])
        for i, inp in enumerate(inputs, 1):
            identifier = [inp[k] for k in ID]
            row = records.get("V" + str(i))
            state, locus, primary, selected = inp["reason"], [""] * 4, "", [""] * 5
            if not state and row is None:
                state = "unmapped_or_rejected"
            if row is not None:
                locus = [row[k] for k in ("chrom", "pos", "ref", "alt")]
                chrom, pos, ref, alt = locus
                primary = row["primary_tx"] or ""
                if chrom not in genome or not 1 <= pos <= len(genome[chrom]):
                    state = "outside_reference"
                elif genome[chrom][pos - 1:pos].upper() != ref.upper():
                    state = "ref_mismatch"
                elif row["score"] is None:
                    state = "no_score"
                else:
                    state = "scored"
                    components = json.loads(row["all_tx"])
                    if not components or any(len(record) != 5 for record in components):
                        raise ValueError("Unexpected VEST transcript result structure")
                    for record in components:
                        probability(record[1])
                        probability(record[2])
                    best = max(range(len(components)), key=lambda j: components[j][1])
                    selected = [row[k] for k in ("tx", "score", "pval", "bp4", "pp3")]
                    if any((components[best][j] or "") != (selected[j] or "") for j in range(5)):
                        raise ValueError("Original primary selection disagrees with its transcript vector")
                    for j, part in enumerate(components):
                        tx.writerow(identifier + locus + part + [str(j == best).lower()])
            counts[state] += 1
            ann.writerow(identifier + locus + [primary] + selected + [state])
    return dict(sorted(counts.items()))


def main():
    work = Path.cwd().resolve()
    modules = Path(sys.argv[1]).resolve()
    assembly, cores, seconds = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    original = work / "original"
    genome = validate(modules)
    with (original / "input.tsv").open(newline="") as stream:
        inputs = list(csv.DictReader(stream, delimiter="\t"))
    status, records = {}, {}
    if any(not item["reason"] for item in inputs):
        status = run_framework(original, modules, assembly, cores, seconds)
        records = original_records(original / "result.sqlite")
    counts = export(work, inputs, records, genome)
    report = dict(input_alleles=len(inputs), mapped_alleles=len(records), states=counts,
                  upstream_input_errors=status.get("num_error_input", 0), original_run=bool(status),
                  core="3.2.4", vest="4.5.2", data_release="4.0.0", hg38_mapper="1.47.1",
                  module_code_sha256=SOURCE, verified_data_file_sizes=DATA)
    (work / "source-summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as error:
        print(str(error), file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, ImportError, sqlite3.Error) as error:
        print(f"{type(error).__name__}: {error}", file=sys.stderr)
        sys.exit(2)
