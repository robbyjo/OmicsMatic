"""P171. Compare both real caller stages and independently check public cohort decisions."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path, compressed=False):
    with (gzip.open(path, "rb") if compressed else path.open("rb")) as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verified(root, files):
    for name, entry in files.items():
        path = root / name
        if not path.is_file():
            raise FileNotFoundError(name)
        require(digest(path) == entry["sha256"], "Source mismatch " + name)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def calls(path):
    with gzip.open(path, "rb") as f:
        return [row for row in f if not row.startswith(b"#")]


def run(args, folder, env=None, expected=0):
    p = subprocess.run(args, cwd=folder, stdin=subprocess.DEVNULL, capture_output=True, env=env, timeout=360)
    require(p.returncode == expected, str(args[0]) + " unexpected exit " + str(p.returncode)
            + " " + (p.stdout + p.stderr)[-600:].decode(errors="replace"))
    return p


def analyze(jar, folder, label, params, expected=0):
    target = folder / label
    process = run(["java", "-XX:ActiveProcessorCount=1", "-Xmx768m", "-jar", jar, "lush-dnaseq",
                   *params, "--out", target], folder, expected=expected)
    status = json.loads((target / "analysis-status.json").read_text())
    require(status["exit_code"] == expected and (target / "manifest.yaml").is_file(), label)
    require(not (target / "run").exists(), "Unpublished files retained")
    if expected:
        marker = {2: "FAIL2", 3: "SKIP3"}[expected]
        require(marker in (target / "WARNINGS.md").read_text() and marker.encode() in process.stderr, label)
        for name in ("retained.vcf", "calls.g.vcf.gz", "genotypes.vcf.gz", "summary.tsv", "sample.tsv", "decisions.tsv"):
            require(not (target / name).exists(), "Unexpected output in " + label)
    return target


def compare_calls(runtime, jar, folder):
    data = runtime / "example_data"
    bam = data / "NA12878.sort.dup.bam"
    ref = data / "ref/chrM.fa"
    hc = runtime / "bin/LUSH_toolkit-HC"
    geno = runtime / "bin/LUSH_toolkit-GenotypeGVCFs"
    env = dict(PATH="/usr/bin:/bin", LC_ALL="C", OMP_NUM_THREADS="1", LD_LIBRARY_PATH=str(hc))
    direct = folder / "direct.g.vcf.gz"
    run([hc / "lush_hc", "HaplotypeCaller", "--nthreads", "1", "-R", ref, "-I", bam,
         "--pcr-indel-model", "NONE", "--base-quality-score-threshold", "20",
         "--emit-ref-confidence", "GVCF", "-O", direct], folder, env)
    call = analyze(jar, folder, "hc", ["call", "--runtime", runtime, "--bam", bam, "--bam-index",
                                       str(bam) + ".bai", "--reference", ref, "--fai", str(ref) + ".fai"])
    gvcf = call / "calls.g.vcf.gz"
    body = calls(direct)
    require(len(body) == 142 and body == calls(gvcf), "HaplotypeCaller record mismatch")
    require(rows(call / "sample.tsv") == [dict(input_sample="NA12878", output_sample="NA12878")], "BAM sample")
    result = {"gvcf_records": len(body), "gvcf_body": hashlib.sha256(b"".join(body)).hexdigest()}
    env["LD_LIBRARY_PATH"] = str(geno)
    for label, reference, sample in [("hc_calls", direct, gvcf), ("example", data / "NA12878.g.vcf.gz",
                                                                 data / "NA12878.g.vcf.gz")]:
        raw = folder / (label + ".vcf.gz")
        run([geno / "lush_genotypegvcfs", reference, raw, "10"], folder, env)
        output = analyze(jar, folder, label, ["genotype", "--runtime", runtime, "--gvcf", sample])
        expected = calls(raw)
        require(len(expected) == 17 and expected == calls(output / "genotypes.vcf.gz"), "Genotype mismatch")
        require(rows(output / "sample.tsv") == [dict(input_sample="NA12878", output_sample="GENOTYPES")]
                and "GENOTYPES" in (output / "WARNINGS.md").read_text(), "Unexpected sample name handling")
        result[label] = dict(records=len(expected), body=hashlib.sha256(b"".join(expected)).hexdigest())
        if label == "hc_calls":
            variants = analyze(jar, folder, "metrics", ["filter", "--vcf", raw])
            actual = rows(variants / "decisions.tsv")
            expected_decisions = []
            for line in expected:
                f = line.decode().split("\t")
                snp = len(f[3]) == len(f[4]) == 1
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                limits = {"QD": (2, None), "MQRankSum": (-12.5, None), "ReadPosRankSum": (-8, None),
                          "FS": (None, 60 if snp else 200), "SOR": (None, 3 if snp else 10)}
                if snp:
                    limits["MQ"] = (40, None)
                failed = any((lo is not None and float(info[k]) < lo) or (hi is not None and float(info[k]) > hi)
                             for k, (lo, hi) in limits.items() if k in info)
                expected_decisions.append("REJECT" if failed else "UNRESOLVED" if limits.keys() - info.keys() else "KEEP")
            require([row["decision"] for row in actual] == expected_decisions, "Control threshold mismatch")
            result["metric_control"] = dict(Counter(expected_decisions))
    for name, rt, source, code in [("missing", folder / "missing-runtime", gvcf, 3),
                                   ("wrong_type", runtime, raw, 2), ("corrupt", folder / "bad", gvcf, 2)]:
        if name == "corrupt":
            shutil.copytree(geno, rt / "bin" / geno.name)
            for path in ("license", "bin/version"):
                shutil.copyfile(runtime / path, rt / path)
            (rt / "bin" / geno.name / "lush_genotypegvcfs").write_bytes(b"invalid")
        analyze(jar, folder, name, ["genotype", "--runtime", rt, "--gvcf", source], code)
        result[name] = code
    return result


def compare_interval(record, path, jar, folder):
    require(record["uncompressed_sha256"] == digest(path, True), "Unexpected published interval")
    # Check this released GT-only interval independently. Do not infer pre-imputation quality.
    tag = path.name.split(".")[0]
    base = ["filter", "--vcf", path]
    default = analyze(jar, folder, tag + "-paper", base)
    observed = analyze(jar, folder, tag + "-authors", base + ["--rules", "authors", "--missing", "ignore"])
    require(json.loads((default / "analysis-status.json").read_text())["status"] == "NO_RESULT", "Absent metrics")
    require("IGNORED_" in (observed / "WARNINGS.md").read_text(), "Missing opt-in warning")
    run(["vcftools", "--gzvcf", path, "--max-missing", "0.8", "--min-alleles", "2", "--max-alleles", "2",
         "--maf", "0.05", "--recode", "--recode-INFO-all", "--out", tag], folder)
    with (folder / (tag + ".recode.vcf")).open() as upstream:
        sites = [tuple(line.split("\t")[:5]) for line in upstream if not line.startswith("#")]
    retained = []
    counts = Counter()
    with gzip.open(path, "rt") as vcf, (observed / "retained.vcf").open() as keep:
        a, b = rows(default / "decisions.tsv"), rows(observed / "decisions.tsv")
        for line in vcf:
            if line.startswith("#"):
                require(line == keep.readline(), "Changed header")
                continue
            f = line.rstrip("\n").split("\t")
            require(len(f) == 745 and f[8] == "GT" and f[6] == "PASS" and "," not in f[4], "Unexpected cohort")
            require(all(g in {"0|0", "0|1", "1|0", "1|1"} for g in f[9:]), "Expected phased diploid data")
            alt = sum(g.count("1") for g in f[9:])
            common = min(alt, 1472-alt) / 1472 >= 0.05
            short = abs(len(f[3])-len(f[4])) < 50
            if common:
                retained.append(tuple(f[:5]))
            i = counts["records"]
            counts["records"] += 1
            counts["rare"] += int(not common)
            counts["too_long"] += int(not short)
            for row in (a[i], b[i]):
                require([row[k] for k in ("chrom", "pos", "id", "ref", "alt")] == f[:5], "Site mismatch")
            require(a[i]["decision"] == ("UNRESOLVED" if short else "REJECT")
                    and "MISSING_QD" in a[i]["reasons"], "Paper decision")
            require(b[i]["decision"] == ("KEEP" if short and common else "REJECT")
                    and "IGNORED_QD" in b[i]["reasons"], "Script decision")
            if short and common:
                counts["retained"] += 1
                require(keep.readline() == line, "Altered or omitted calls")
        require(not keep.readline() and len(a) == len(b) == counts["records"] == record["records"], "Row count")
    require(retained == sites, "VCFtools call-rate and MAF comparison")
    counts["vcftools"] = len(sites)
    counts["unresolved"] = sum(row["decision"] == "UNRESOLVED" for row in a)
    counts["samples"] = 736
    return dict(counts, audit_sha256=digest(observed / "decisions.tsv"), retained_sha256=digest(observed / "retained.vcf"))


def verify(args):
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose a new report path")
    manifest = Path(__file__).with_name("sources.json")
    pin = json.loads(manifest.read_text())
    runtime = args.runtime.resolve(strict=True)
    jar = args.jar.resolve(strict=True)
    for command in ("java", "vcftools"):
        if not shutil.which(command):
            raise FileNotFoundError("Supply " + command)
    verified(runtime, pin["upstream"]["files"])
    version = run(["vcftools", "--version"], Path.cwd())
    require(b"0.1.16" in version.stdout + version.stderr, "Check VCFtools 0.1.16")
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        report = dict(status="PASS", jar_sha256=digest(jar), verifier_sha256=digest(Path(__file__)),
                      sources_sha256=digest(manifest), runtime=compare_calls(runtime, jar, folder))
        for record in pin["intervals"]:
            path = (args.intervals / record["filename"]).resolve(strict=True)
            report[path.name] = compare_interval(record, path, jar, folder)
    verified(runtime, pin["upstream"]["files"])
    with args.out.open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "runtime", "intervals", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIP3. Supply permitted files or programs or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.TimeoutExpired, EOFError, IndexError, KeyError) as exc:
        print("FAIL2. Check the release, controls and report path.", exc, file=sys.stderr)
        sys.exit(2)
