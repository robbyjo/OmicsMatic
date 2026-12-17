"""Check graph-tables conversion against igraph and tidygraph on synthetic data."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "work", "receipt", "rscript"):
        parser.add_argument("--" + key, type=Path, required=True)
    options = parser.parse_args()
    work = options.work.resolve()
    receipt = options.receipt.resolve()
    check(not receipt.exists(), "Choose a new receipt path")
    jar = options.jar.resolve(strict=True)
    runtime = options.rscript.resolve(strict=True)
    java = options.java.resolve(strict=True)
    reference = Path(__file__).resolve().with_name("reference.R")
    jar_sha = sha(jar)
    work.mkdir()
    def invoke(label, args, code=0, required=None, rscript=runtime):
        out = work / label
        proc = subprocess.run([java, "-jar", jar, "graph-tables", *args, "--rscript", rscript,
                               "--out", out, "--no-config", "--no-log"], cwd=work, timeout=360,
                              capture_output=True, text=True, errors="replace")
        check(proc.returncode == code, f"{label} exit {proc.returncode}\n{proc.stdout}\n{proc.stderr}")
        status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
        check(status["exit_code"] == code, status)
        if required:
            warning = (out / "WARNINGS.md").read_text(encoding="utf-8")
            check(required in warning and required in proc.stderr, warning)
        if code:
            marker = {2: "FAIL2", 3: "SKIP3"}[code]
            check(marker in warning and marker in proc.stderr, warning)
            check(not any(p.suffix in (".rds", ".input", ".types", ".tsv", ".R") for p in out.rglob("*")),
                  f"{label} published partial results")
        return out

    nodes = work / "nodes.tsv"
    edges = work / "edges.tsv"
    nodes.write_text("name\tlogFC\tpadj\tgroup\n001\t-0.2\t1e-12\ttarget\nA\tNA\tNA\tsource\n"
                     "B\t0.5\t0.75\tboth\nNA\t\t\tisolated\n", encoding="utf-8")
    edge_rows = ("from\tto\timportance\ttag\nA\t001\t0.1\tNA\nA\tB\t0.6\t007\n"
                 "A\tB\t0.2\tlabel with space\nB\tA\t0.6\treverse\nB\tB\t0.2\tloop\n")
    edges.write_text(edge_rows, encoding="utf-8")
    args = ["convert", "--nodes", nodes, "--node-numbers", "logFC,padj",
            "--edge-numbers", "importance", "--edges", edges]
    out = invoke("valid", args)
    versions, = table(out / "versions.tsv")
    subprocess.run([runtime, "--vanilla", reference, out / "graph.rds"],
                   cwd=work, check=True, timeout=300)
    converted = table(out / "nodes.tsv")
    source = table(nodes)
    check(len(converted) == len(source), "Changed node count")
    for row, expected in zip(converted, source):
        for key in ("name", "group"):
            check(row[key] == expected[key], row)
        for key in ("logFC", "padj"):
            if expected[key] in ("NA", ""):
                check(row[key] == "NA", row)
            else:
                check(float(row[key]) == float(expected[key]), row)
    index = {row["name"]: str(i) for i, row in enumerate(source, start=1)}
    converted = table(out / "edges.tsv")
    source = table(edges)
    check(len(converted) == len(source), "Changed edge count")
    for row, expected in zip(converted, source):
        check((row["from"], row["to"]) == (index[expected["from"]], index[expected["to"]]), row)
        check(row["tag"] == expected["tag"], row)
        check(float(row["importance"]) == float(expected["importance"]), row)
    invoke("missing", args, 3, "Cannot start", work / "missing-Rscript")
    invalid = work / "invalid.tsv"
    invalid.write_text(edge_rows.replace("001", "Unknown"), encoding="utf-8")
    invoke("unknown", args[:-1] + [invalid], 2, "Unknown endpoint")
    duplicate = work / "duplicate.tsv"
    duplicate.write_text(nodes.read_text(encoding="utf-8") + "A\tNA\tNA\tclone\n", encoding="utf-8")
    invoke("duplicate", args[:2] + [duplicate] + args[3:], 2, "Repeated node")
    check(sha(jar) == jar_sha, "Jar changed during verification")
    result = {"command": "graph-tables", "paper": "P100", "fixture": "synthetic directed network",
              "jar_sha256": jar_sha, "verifier_sha256": sha(Path(__file__)),
              "reference_sha256": sha(reference), "versions": versions, "vertices": len(index),
              "directed_edges": len(source), "exact_graph_and_table_comparison": True,
              "exit_checks": {"missing_runtime": 3, "unknown_endpoint": 2, "duplicate_node": 2}}
    with receipt.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, sort_keys=True, indent=2)
        stream.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
