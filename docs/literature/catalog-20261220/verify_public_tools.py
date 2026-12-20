#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare five packaged result operations to deterministic synthetic controls, offline."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(java, jar, root):
    inputs = {
        "info.tsv": "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n"
                    "contig_1\t10\t8\tN\tN\t1\t*\t1\ncontig_2\t4\t2\tY\tN\t1\t*\t2\n",
        "events.txt": "c:2 c_pilon:2 C T\n",
        "before.fa": ">c\nACGA\n", "after.fa": ">c_pilon\nATGA\n",
        "counts.tsv": "position\tprimary\tcontrol\n-2\t0\t1\n-1\t0\t1\n0\t5\t1\n1\t0\t1\n2\t0\t1\n",
        "taxonomy.tsv": "M1\td__Bacteria;p__A;c__B;o__C;f__D;g__G;s__G sp000001\n",
        "align.tsv": "platform\tpaf\nHiFi\treads.paf\n",
        "reads.paf": "r1\t20\t0\t20\t+\tchr1\t100\t0\t20\t20\t20\t60\ttp:A:P\tcg:Z:20M\n",
        "bound.tsv": "id\ttarget\tposition\njoinA\tchr1\t10\n",
    }
    for name, body in inputs.items():
        (root / name).write_bytes(body.encode())
    cases = {
        "flye": ("inspect --info info.tsv", "summary.tsv", "2\t14\t10\t"),
        "gtdbtk": ("summarize --taxonomy taxonomy.tsv", "classifications.tsv", "M1\td__Bacteria;"),
        "pilon": ("changes --changes events.txt --draft before.fa --polished after.fa",
                  "fasta-check.tsv", "c\tc_pilon\tverified\t4\t4\t1\t3"),
        "centrimo": ("enrich-sites --counts counts.tsv --total-sites 5 --control-total-sites 5 "
                     "--sequence-length 7 --motif-width 3", "best.tsv", ""),
        "winnowmap": ("support --alignments align.tsv --boundaries bound.tsv --min-flank 3 --min-mapq 20",
                      "support.tsv", "joinA\t"),
    }
    results = {}
    for tool, (args, table, prefix) in cases.items():
        def run(command, out, status):
            target = root / out
            proc = subprocess.run([java, "-jar", jar, tool, *command, "--out", target, "--no-log", "--no-config"],
                                  cwd=root, timeout=120, capture_output=True)
            assert proc.returncode == status, (tool, status, proc.stderr[-700:])
            if status:
                assert b"SKIP3" in (target / "WARNINGS.md").read_bytes(), tool
                assert not (target / table).exists(), tool
            return target

        commands = args.split()
        result = run(commands, tool, 0)
        lines = (result / table).read_text(encoding="utf8").splitlines()
        assert len(lines) == 2 and lines[1].startswith(prefix), (tool, lines)
        if tool == "centrimo":
            assert lines[1].split("\t")[1:7] == ["0.0", "1", "5", "5.0", "5", "0.2"], lines
        if tool == "gtdbtk":
            assert lines[1].split("\t")[2:5] == ["assigned", "species", "Bacteria"], lines
        if tool == "winnowmap":
            assert "observed-target\t1\t1\t1\t1\t1\t1\t1\t0" in lines[1], lines
        failures = commands.copy()
        failures[2] = "missing-file"
        run(failures, tool + "-missing", 3)
        results[tool] = dict(table=table, cells=next(csv.reader([lines[1]], delimiter="\t")),
                             tables={p.name: sha(p) for p in sorted(result.glob("*.tsv"))}, missing_exit=3)
    return results


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    opt = parser.parse_args()
    if opt.out.exists():
        raise SystemExit("Choose a new JSON path.")
    java = shutil.which(opt.java)
    if not java:
        raise SystemExit("Supply a Java executable.")
    jar = opt.jar.resolve(strict=True)
    checksum = sha(jar)
    with tempfile.TemporaryDirectory(prefix="catalog-tools-") as d:
        data = verify(java, jar, Path(d))
    assert checksum == sha(jar)
    report = dict(jar_sha256=checksum, verifier_sha256=sha(Path(__file__)), cases=data, status="verified")
    with opt.out.open("x", encoding="utf8", newline="\n") as fp:
        json.dump(report, fp, indent=2, sort_keys=True)
        fp.write("\n")


if __name__ == "__main__":
    main()
