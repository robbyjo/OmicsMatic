"""Compare the packaged adapter with each upstream estimate.R on a synthetic mitochondrial alignment."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def run(command, cwd, env=None, expected=0):
    result = subprocess.run(command, cwd=cwd, env=env, capture_output=True, text=True)
    if result.returncode != expected:
        raise RuntimeError(f"{command[0]} returned {result.returncode} in {cwd}: {result.stderr[-1000:]}")
    return result.stdout


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def controls(where):
    reference = "ACGT" * 8
    other1 = list(reference)
    other2 = list(reference)
    other1[4], other1[12] = "C", "C"
    other2[4], other2[20] = "G", "G"
    panel = [reference, "".join(other1), "".join(other2)]
    (where / "panel.fa").write_text("".join(f">{name}\n{seq}\n" for name, seq in zip(["mt", "p1", "p2"], panel)))
    lines = []
    for i, h in enumerate([0] * 16 + [1] * 5 + [2] * 4):
        seq = panel[h]
        if i == 0:
            seq = seq[:2] + "T" + seq[3:]
        lines.append(f"r{i+1}\t0\tmt\t1\t60\t32M\t*\t0\t0\t{seq}\t{'I' * 32}\n")
    (where / "reads.sam").write_text("".join(lines))
    # The second header contig has no reads; mitochondrial-only input can legitimately retain it.
    (where / "input.sam").write_text("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:mt\tLN:32\n@SQ\tSN:nuclear\tLN:50000\n" + "".join(lines))
    return len(lines)


def check(args):
    work, jar = args.work.resolve(), args.jar.resolve()
    work.mkdir()
    count = controls(work)
    report = dict(status="PASS", input="generated mitochondrial alignment control", reads=count, genomes=3,
                  iterations=256, seed=11, threads=1, alpha=0.1, releases={})
    cli = [args.java, "-jar", str(jar), "contammix", "original"]
    source_boot = ("options(mc.cores=1); set.seed(11); "
                   "source(system.file('exec/estimate.R', package='contamMix'))\n")
    (work / "bootstrap.R").write_text(source_boot)
    export = """load("source.Rdata")
    ans <- contamMix:::x_AnalyzeChains(res$chains)
    stopifnot(nrow(res$mnMatrix)==25)
    capture.output(contamMix:::print.contamMix(res,tabDelim=TRUE),file="source-line.tsv")
    options(digits=17)
    write.table(do.call(rbind,res$chains),"source-trace.tsv",row.names=FALSE,sep="\\t",quote=FALSE)
    """
    (work / "export.R").write_text(export)
    for version in ["1.0-10", "1.0-11"]:
        # v1.0-10 forces detectCores(); one chain ensures a serial upstream stream.
        chains = 1 if version == "1.0-10" else 2
        root = args.runtimes.resolve() / version
        rscript = (root / "rscript").read_text().strip()
        env = os.environ.copy()
        env["R_LIBS"] = os.pathsep.join([str(root / "library"), *(root / "r-library-paths").read_text().splitlines()])
        env["OMP_NUM_THREADS"] = env["OPENBLAS_NUM_THREADS"] = "1"
        official = [rscript, "--vanilla", "bootstrap.R", "--samFn", "reads.sam", "--malnFn", "panel.fa",
                    "--nIter", "256", "--nChains", str(chains), "--alpha", "0.1", "--saveData", "source.Rdata", "--saveMN", "--tabOutput"]
        if version == "1.0-11":
            official += ["--nrThreads", "1"]
        printed = run(official, work, env)
        run([rscript, "--vanilla", "export.R"], work, env)
        dest = work / ("adapter-" + version)
        options = ["--runtime", str(root), "--revision", version, "--iterations", "256", "--chains", str(chains),
                   "--alpha", "0.1", "--seed", "11", "--threads", "1", "--out", str(dest)]
        run([*cli, "--bam", "input.sam", "--alignment", "panel.fa", *options], work, env)
        assert (dest / "counts.mn").read_bytes() == (work / "reads.sam.mn").read_bytes()
        assert (dest / "original-summary.tsv").read_bytes() == (work / "source-line.tsv").read_bytes()
        src = table(work / "source-trace.tsv")
        traced = table(dest / "trace.tsv")
        assert len(src) == len(traced) == 256 * chains
        for i, (s, a) in enumerate(zip(src, traced)):
            assert int(a["chain"]) == i // 256 + 1 and int(a["iteration"]) == i % 256 + 1
            assert float(a["authentic"]) == float(s["0"]) and float(a["log_likelihood"]) == float(s["lik"])
        row = table(dest / "summary.tsv")[0]
        assert all(math.isclose(float(row["contamination_" + left]), 1-float(row["authentic_" + right]), abs_tol=2e-15)
                   for left, right in (("map", "map"), ("lower", "upper"), ("upper", "lower")))
        assert int(row["informative_reads"]) == count and int(row["prototypes"]) == 3
        report["releases"][version] = dict(source_commit=(root / "source-commit").read_text().strip(),
              counts_byte_identical=True, original_print_byte_identical=True, all_trace_values_equal=True,
              direct_cli_stdout_matches_method=printed.strip() == (work / "source-line.tsv").read_text().strip(),
              chains=chains, trace_rows=len(src), authentic_to_contamination_checked=True, counts_sha256=digest(dest / "counts.mn"),
              synthetic_source_line_sha256=digest(work / "source-line.tsv"))
    # Use final release for precomputed counts and prominent no-result diagnostics.
    dest2 = work / "from-mn"
    options[options.index("--out") + 1] = str(dest2)
    run([*cli, "--mn", str(dest / "counts.mn"), *options], work, env)
    assert (dest2 / "summary.tsv").read_bytes() == (dest / "summary.tsv").read_bytes()
    assert (dest2 / "trace.tsv").read_bytes() == (dest / "trace.tsv").read_bytes()
    report["precomputed_mn_identical"] = True
    bad = work / "invalid-empty.mn"
    bad.write_text("#error:\t0\t0\n")
    options[options.index("--out") + 1] = str(work / "empty")
    run([*cli, "--mn", str(bad), *options], work, env, expected=2)
    assert (work / "empty/WARNINGS.md").exists() and not (work / "empty/summary.tsv").exists()
    report["no_informative_reads_exit_2_without_estimate"] = True
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "runtimes", "work", "report"):
        parser.add_argument("--" + arg, required=True, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    result = check(args)
    args.report.write_text(json.dumps(result, indent=2) + "\n")
    print("PASS: both upstream releases, all sampled trace values, M,N counts and no-result handling.")
