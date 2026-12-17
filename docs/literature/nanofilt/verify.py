#!/usr/bin/env python3
"""Compare the Java command with the installed NanoFilt 2.8.0 executable on synthetic records."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def record(name, quality, seq=None):
    return f"@{name} example\n{seq if seq is not None else 'N'*len(quality)}\n+\n{quality}\n"


def fixtures():
    thresholds = ["--length", "800", "--maxlength", "1800", "--quality", "10"]
    # Each ID is synthetic. Include exact and adjacent lengths at every legal Phred value.
    grid = "".join(record(f"r{n}_{q}", chr(q+33)*n)
                   for n in (799, 800, 801, 1200, 1799, 1800, 1801) for q in range(94))
    yield "P217", grid, thresholds, None
    yield "reported", grid, thresholds, (
        "read_id\tmean_qscore_template\n" +
        "".join(f"r{n}_{q}\t{q}\n" for n in (799, 800, 801, 1200, 1799, 1800, 1801) for q in range(94)))
    mixed = "".join(record(f"mix{i}", "!"*i + "I"*(1000-i)) for i in range(120))
    mixed += "".join(record(f"alt{i}", (chr(33+i)+"I")*500) for i in range(94))
    yield "mixed", mixed, thresholds, None
    yield "no-passing", record("low", "!"*801), thresholds, None
    yield "long", record("long", "I+"*100000), ["--quality","10"], None
    sample = (record("a/1", "5!!5", "acgn") + record("a/2", "IIII", "NNNS")
              + record("b", "IIII", "ggcc") + record("a/1", "IIII", "ACNN")
              + record("c", "IIIIII", "NNNCGn"))
    yield "defaults", sample, [], None
    yield "limits", sample, ["--minGC","0.25","--maxGC","0.5"], None
    cuts = ["--headcrop","1","--tailcrop","2","--length","2","--maxlength","6"]
    yield "trim", sample, cuts, None
    yield "trim-no-tail", sample, ["--headcrop","1","--tailcrop","0"], None
    yield "trim-max", sample, ["--tailcrop","1","--maxlength","4"], None
    summary = ("read_id\tmean_qscore_template\tmean_qscore_2d\n"
               "a/1\t9\t11\na/2\t10\t9.5\nb\tNA\t10\na/1\t12\t5\n")
    for kind in ("1D", "2D", "1D2"):
        yield "summary-"+kind, sample, cuts+["--readtype",kind,"--quality","10","--minGC","0.75"], summary
    yield "summary-fully-cropped", sample, ["--headcrop","6"], summary
    uniform = "".join(record(f"q{q}", chr(33+q)*97) for q in range(94))
    for cutoff in (1, 5, 7, 9, 11, 15, 20, 30, 40, 60, 93):
        yield "tie-"+str(cutoff), uniform, ["--quality",str(cutoff)], None


def command(args, cwd):
    res = subprocess.run(args, cwd=cwd, capture_output=True, timeout=120)
    check(res.returncode == 0, (args[0], res.returncode, res.stderr.decode(errors="replace")[-500:]))
    return res.stdout.replace(b"\r\n", b"\n")


def executable(name):
    found = shutil.which(name)
    check(found, f"Missing executable {name}. Supply an installed local path.")
    return str(Path(found).resolve())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", default="NanoFilt")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose an unused output path")
    binary, java = executable(args.reference), executable(args.java)
    jar = args.jar.resolve(strict=True)
    check(importlib.metadata.version("NanoFilt") == "2.8.0", "Use the same Python environment as NanoFilt 2.8.0")
    from nanofilt.NanoFilt import ave_qual
    from nanofilt import NanoFilt
    results = {}
    max_delta = 0.0
    with tempfile.TemporaryDirectory() as d:
        cwd = Path(d)
        check(command([binary, "--version"], cwd).strip() == b"NanoFilt 2.8.0", "Wrong NanoFilt release")
        source, scores = cwd/"reads.fastq", cwd/"scores.tsv"
        for name, text, flags, summary in fixtures():
            source.write_bytes(text.encode("ascii"))
            if summary:
                scores.write_bytes(summary.encode("ascii"))
                flags = flags+["--summary", str(scores)]
            expected = command([binary, *flags, source], cwd)
            dest = cwd / name
            command([java, "-jar", jar, "nanofilt", "filter", "--input", source, *flags,
                     "--out", dest, "--no-config"], cwd)
            actual = (dest/"filtered.fastq").read_bytes().replace(b"\r\n", b"\n")
            check(expected == actual, (name, "output differs", sha(expected), sha(actual)))
            status = json.loads((dest/"analysis-status.json").read_text(encoding="utf8"))
            check(status["status"] == ("completed" if expected else "NO_RESULT"), (name, status))
            with (dest/"decisions.tsv").open(encoding="utf8", newline="") as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            lines = text.splitlines()
            check(len(rows)*4 == len(lines), name)
            kept = [r for r in rows if r["kept"] == "true"]
            check(len(kept) == status["output_records"] == len(expected.splitlines())//4, name)
            check([r["read_id"] for r in kept] == [x[1:].split()[0] for x in expected.decode().splitlines()[::4]], name)
            for i, row in enumerate(rows):
                check(row["read_id"] == lines[4*i][1:].split()[0] and int(row["row"]) == i+1, name)
                if row["quality_source"] in ("fastq", "fallback"):
                    ref = ave_qual([ord(q)-33 for q in lines[4*i+3]])
                    val = float(row["mean_qscore"])
                    check(math.isclose(val, ref, rel_tol=0, abs_tol=5e-14), (name, i, val, ref))
                    max_delta = max(max_delta, abs(val-ref))
            if name in ("P217", "reported"):
                tie = next(r for r in rows if r["read_id"] == "r800_10")
                results[name] = dict(at_800_q10=dict(score=tie["mean_qscore"], kept=tie["kept"]))
            else:
                results[name] = {}
            results[name].update(total=len(rows), retained=len(kept), fastq_sha256=file_hash(source),
                                 summary_sha256=file_hash(scores) if summary else None,
                                 output_sha256=sha(actual), original_sha256=sha(expected))
    report = dict(jar_sha256=file_hash(jar), executable_sha256=file_hash(binary),
                  module_sha256=file_hash(NanoFilt.__file__), python=platform.python_version(),
                  versions={p: importlib.metadata.version(p) for p in ("NanoFilt","biopython","pandas")},
                  cases=results, max_score_delta=max_delta, decisions=sum(v["total"] for v in results.values()),
                  passed=sum(v["retained"] for v in results.values()))
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(len(results), "cases,", report["decisions"], "decisions,", report["passed"], "retained")
    print("Maximum score difference", max_delta)


if __name__ == "__main__":
    main()
