# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison of the packaged rtg-eval operation and original RTG Tools.

Python 3.11+. Supply an installed RTG 3.8.4 or 3.12.1 JAR and Java. With no
data options this runs a synthetic suite. Supply --reference, --baseline and
--calls together to compare one local control with both GQ and QUAL instead.
The public-control mode accepts a plain FASTA and plain or BGZF VCFs. All
indexing takes place on private copies. No downloads or installations.
"""
import argparse
from decimal import Decimal
import gzip
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


SUMMARY = "threshold tp_base tp_call fp fn precision recall f1".split()
VARCALL = "locus tool sample type total_base total_call threshold score tp_base fp tp_call fn precision recall f1".split()
ROC = {"snps": "snp_roc.tsv.gz", "indels": "non_snp_roc.tsv.gz", "all": "weighted_roc.tsv.gz"}
SPLITS = ("tp", "tp-baseline", "fp", "fn")
BASE = [(21, "A", "C", 50, 42), (41, "A", "G", 50, 40),
        (121, "AC", "GT", 50, 36), (961, "A", "C", 60, 51)]
CALLS = [(21, "A", "C", 50, 42), (61, "A", "G", 7, 1), (121, "A", "G", 50, 10),
         (122, "C", "T", 50, 9), (981, "A", "G", 60, 51)]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def hashes(paths):
    return {name + "_sha256": sha(path) for name, path in paths.items()}


def snapshot(folder):
    return {p.relative_to(folder).as_posix(): sha(p) for p in folder.rglob("*") if p.is_file()}


def write_vcf(path, rows, gq=True):
    with path.open("x", encoding="ascii", newline="\n") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=chr22,length=1000>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        if gq:
            f.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\n")
        for pos, ref, alt, qual, score in rows:
            sample = f"GT:GQ\t0/1:{score}" if gq else "GT\t0/1"
            f.write(f"chr22\t{pos}\t.\t{ref}\t{alt}\t{qual}\tPASS\t.\t{sample}\n")


def normalized(stream):
    # RTG writes invocation paths into the command-line comments. Preserve the
    # release, totals, score definition, sample header, ordering and all data.
    header = True
    for line in stream:
        if header and line.startswith(b"#"):
            if line.startswith((b"##CL=", b"#CL ", b"##fileDate=", b"#Date ")):
                continue
        else:
            header = False
        yield line


def compare_gzip(original, result):
    digest = hashlib.sha256()
    with gzip.open(original, "rb") as a, gzip.open(result, "rb") as b:
        for i, (left, right) in enumerate(zip_longest(normalized(a), normalized(b)), 1):
            assert left == right, (original.name, "decompressed content differs on line", i)
            digest.update(left)
    return digest.hexdigest()


def check_summary(original, output):
    lines = original.read_text(encoding="utf8").splitlines()
    assert lines[0].split() == ("Threshold True-pos-baseline True-pos-call False-pos False-neg "
                                "Precision Sensitivity F-measure").split(), "Unexpected RTG summary header"
    expected = [s.split() for s in lines[1:] if s.strip() and set(s.strip()) != {"-"}]
    assert expected and all(len(row) == len(SUMMARY) for row in expected), "Malformed RTG summary"
    actual = [s.split("\t") for s in output.read_text(encoding="utf8").splitlines()]
    assert actual[0] == SUMMARY, "Converted summary header"
    assert actual[1:] == expected, "Converted thresholds or counts differ from RTG"
    totals, = [row for row in expected if row[0] == "None"]
    return len(expected), [int(value) for value in totals[1:5]]


def thresholds(path):
    """Reconstruct P247 process_file selection without sorting or interpolation."""
    totals = {}
    selected = {0: None, 1: None, 10: None}
    with gzip.open(path, "rt", encoding="utf8") as f:
        for line in f:
            if line.startswith("#"):
                for key in ("baseline", "call"):
                    if f"total {key} variants" in line:
                        totals[key] = int(line.rsplit(":", 1)[1])
                continue
            fields = line.split()
            assert 1 <= len(fields) <= 8, "Unexpected ROC row"
            score = float("inf") if fields[0] == "None" else float(fields[0])
            values = [format(value, ".10g") for value in [score, *map(float, fields[1:])]]
            for threshold in selected:
                if score >= threshold:
                    selected[threshold] = values + ["NA"] * (8 - len(values))
    base, calls = totals["baseline"], totals["call"]
    for threshold, row in selected.items():
        yield threshold, [str(base), str(calls), *(row or ["NA", "0", "0", "0", str(base), "NA", "NA", "NA"])]


def check_varcall(direct, output, tags):
    wanted = {(ty, t): values for ty, filename in ROC.items() for t, values in thresholds(direct / filename)}
    with output.open(encoding="utf8") as f:
        lines = (line.rstrip("\r\n").split("\t") for line in f if not line.startswith("#"))
        assert next(lines) == VARCALL, "P247 varcall header"
        for row in lines:
            assert len(row) == len(VARCALL) and row[:3] == tags, "P247 metadata or column count"
            key = row[3], int(row[6])
            assert key in wanted, "Unexpected or duplicate P247 stratum"
            for actual, expected in zip(row[4:6] + row[7:], wanted.pop(key), strict=True):
                if expected in ("NA", "inf"):
                    assert actual == expected, (key, "missing or infinite value changed")
                else:
                    assert Decimal(actual) == Decimal(expected), (key, "P247 numerical difference")
    assert not wanted, "Missing P247 thresholds"
    return sha(output)


def run_suite(root, paths, tags, log):
    env = {k: v for k, v in os.environ.items()
           if k.upper() in {"PATH", "PATHEXT", "SYSTEMROOT", "WINDIR", "COMSPEC", "SYSTEMDRIVE"}}
    env.update(HOME=str(root), USERPROFILE=str(root), TEMP=str(root), TMP=str(root),
               TMPDIR=str(root), LC_ALL="C")
    original = [paths["java"], "-Xmx2g", "-Dusage=false", "-Dtalkback=false", "-jar", paths["rtg_jar"]]
    cli = [paths["java"], "-jar", paths["jar"], "rtg-eval"]
    cases = {}
    supplied = "reference" in paths

    def execute(label, args, cwd=root, expect=0):
        log.write(("\n--- " + label + " ---\n").encode())
        log.flush()
        result = subprocess.run(args, cwd=cwd, stdin=subprocess.DEVNULL, stdout=log,
                                stderr=subprocess.STDOUT, env=env, timeout=600)
        if result.returncode != expect:
            raise RuntimeError(f"{label} expected exit {expect}, observed {result.returncode}")
        return result.returncode

    def prep(name, key, rows, gq=True):
        vcf = root / (name + ".vcf")
        bgzf = root / (name + ".vcf.gz")
        if supplied:
            with paths[key].open("rb") as f:
                compressed = f.read(2) == b"\x1f\x8b"
            shutil.copyfile(paths[key], bgzf if compressed else vcf)
        else:
            write_vcf(vcf, rows, gq)
        if not bgzf.exists():
            execute(name + " bgzip", [*original, "bgzip", vcf.name])
        index = root / (bgzf.name + ".tbi")
        if not index.is_file():
            execute(name + " index", [*original, "index", bgzf.name])
        assert index.stat().st_size and bgzf.stat().st_size, "Missing compressed VCF or index"
        return bgzf

    ref = root / "ref.fa"
    if supplied:
        shutil.copyfile(paths["reference"], ref)
    else:
        ref.write_bytes(b">chr22\n" + (b"ACGT" * 20 + b"\n") * 12 + b"ACGT" * 10 + b"\n")
    bed = root / "locus.bed"
    if "regions" in paths:
        with paths["regions"].open("rb") as src:
            opener = gzip.open if src.read(2) == b"\x1f\x8b" else open
        with opener(paths["regions"], "rb") as src, bed.open("xb") as dst:
            shutil.copyfileobj(src, dst)
    elif not supplied:
        bed.write_bytes(b"chr22\t0\t950\n")
    else:
        bed = None
    base = prep("base", "baseline", BASE)
    calls = prep("calls", "calls", CALLS)
    execute("format", [*original, "format", "-o", "ref.sdf", "ref.fa"])

    def command(output, runtime, truth, query, region, qual):
        opts = [*cli, "--rtg-jar", runtime, "--reference", ref, "--baseline", truth, "--calls", query,
                "--out", output, "--no-config", "--no-log"]
        if region is not None:
            opts += ["--regions", region]
        if qual:
            opts += ["--score", "QUAL"]
        elif tags:
            opts += ["--locus", tags[0], "--tool", tags[1], "--sample", tags[2]]
        return opts

    def check(name, truth, query, region, *, qual=False, expected=None, runtime=None, code=0):
        direct = root / ("direct-" + name)
        output = root / ("out-" + name)
        if code == 0:
            args = [*original, "vcfeval", "-b", truth.name, "-c", query.name, "-t", "ref.sdf"]
            if region is not None:
                args += ["-e", region.name]
            args += ["-o", direct.name, "-T", "1"]
            if qual:
                args += ["-f", "QUAL"]
            execute("original " + name, args)
        args = command(output, runtime or paths["rtg_jar"], truth, query, region, qual)
        execute("packaged " + name, args, expect=code)
        state = json.loads((output / "analysis-status.json").read_bytes())
        assert state["exit_code"] == code, (name, "wrong recorded exit")
        warnings = (output / "WARNINGS.md").read_bytes()
        assert warnings.strip(), (name, "empty warning file")
        report = cases[name] = dict(status=state.get("status"), exit_code=code)
        if code:
            assert (b"SKIP3" if code == 3 else b"FAIL2") in warnings, (name, "missing diagnostic")
            for filename in ("eval", "summary.tsv", "varcall.tsv"):
                assert not (output / filename).exists(), (name, "partial result")
            return
        packaged = output / "eval"
        assert (packaged / "summary.txt").read_bytes() == (direct / "summary.txt").read_bytes(), name
        count, totals = check_summary(direct / "summary.txt", output / "summary.tsv")
        if expected is not None:
            assert totals == expected, (name, "unexpected synthetic totals", totals)
        files = [*ROC.values(), *(split + ".vcf.gz" for split in SPLITS)]
        checks = {f: compare_gzip(direct / f, packaged / f) for f in files}
        if tags and not qual:
            report["varcall_sha256"] = check_varcall(direct, output / "varcall.tsv", tags)
            report["varcall_rows"] = 9
        report.update(score="QUAL" if qual else "GQ", summary_rows=count, direct_match=True,
                      tp_base=totals[0], tp_call=totals[1], fp=totals[2], fn=totals[3],
                      summary_sha256=sha(output / "summary.tsv"), normalized_sha256=checks)
        print(name, "TP-base, TP-call, FP, FN", *totals, flush=True)
        return args, output

    expected = None if supplied else [2, 3, 1, 1]
    first, previous = check("gq", base, calls, bed, expected=expected)
    check("qual", base, calls, bed, qual=True, expected=expected)
    if not supplied:
        no_gq = prep("no_gq", None, CALLS, gq=False)
        _, unscored = check("missing_gq", base, no_gq, bed, expected=expected)
        assert "RTG WARNING." in (unscored / "WARNINGS.md").read_text(encoding="utf-8")
        identical = prep("self", None, BASE)
        check("self", base, identical, bed, expected=[3, 3, 0, 0])
        subset = root / "restricted.bed"
        subset.write_bytes(b"chr22\t110\t150\n")
        check("restricted", base, calls, subset, expected=[1, 2, 0, 0])
        check("unrestricted", base, calls, None, expected=[2, 3, 2, 2])
    check("missing_jar", base, calls, bed, runtime=root / "absent.jar", code=3)
    invalid = root / "invalid.jar"
    invalid.write_bytes(b"Invalid RTG runtime\n")
    check("invalid_jar", base, calls, bed, runtime=invalid, code=2)
    before = snapshot(previous)
    execute("existing output", first, expect=2)
    assert snapshot(previous) == before, "Existing results changed"
    cases["reused_output"] = dict(exit_code=2, status="refused", unchanged=True)
    return cases


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "rtg-jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    for key in ("reference", "baseline", "calls", "regions"):
        parser.add_argument("--" + key, type=Path)
    for key in ("locus", "tool", "sample"):
        parser.add_argument("--" + key)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a fresh JSON report path.")
    data = [args.reference, args.baseline, args.calls]
    if (any(data) or args.regions) and not all(data):
        parser.error("Supply --reference, --baseline and --calls together.")
    tags = [args.locus, args.tool, args.sample]
    if any(tags) and not all(tags):
        parser.error("Supply --locus, --tool and --sample together.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply a Java executable.")
    paths = dict(java=Path(java).resolve(strict=True), verifier=Path(__file__))
    for key in ("jar", "rtg_jar", "reference", "baseline", "calls", "regions"):
        value = getattr(args, key)
        if value is not None:
            paths[key] = value.resolve(strict=True)
    before = hashes(paths)
    with tempfile.NamedTemporaryFile(prefix="rtg-check-", suffix=".log", delete=False) as log:
        try:
            with tempfile.TemporaryDirectory(prefix="rtg-eval-") as tmp:
                cases = run_suite(Path(tmp).resolve(), paths, tags if all(tags) else None, log)
            assert hashes(paths) == before, "A verification input changed"
        except Exception as exc:
            log.write(("\nFAILED " + type(exc).__name__ + "\n").encode())
            print("Private temporary comparison log:", log.name, file=sys.stderr)
            raise
    Path(log.name).unlink()
    report = dict(status="verified", scope="supplied control" if all(data) else "synthetic chr22",
                  tags_checked=all(tags), cases=cases, **before)
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
