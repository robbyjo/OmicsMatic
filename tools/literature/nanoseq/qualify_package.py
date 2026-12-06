"""Run the distributed NanoSeq CLI against released caller data and failure controls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def run(args):
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve()
    report = {"jar_bytes": jar.stat().st_size, "jar_sha256": digest(jar)}
    with ZipFile(jar) as z:
        modules = ["Cli", "Collect", "Native", "Original", "Efficiency", "Pipeline"]
        assert all("org/jlinalg/cli/NanoSeq" + m + ".class" in z.namelist() for m in modules)
    results = {}
    base = [str(args.java), "-jar", str(jar), "nanoseq"]
    help_text = subprocess.run(base + ["--help"], check=True, capture_output=True, text=True).stdout
    for op in ["run-original", "site-table-original", "call-substitutions-original", "call-indels-original", "sample-bundles-original",
               "tag-bundles-original", "collect-calls", "burden", "efficiency"]:
        assert op in help_text

    def case(name, operation, options, expected):
        target = work / name
        command = base + [operation, *map(str, options), "--out", str(target)]
        p = subprocess.run(command, capture_output=True, text=True, timeout=90)
        assert p.returncode == expected, (name, p.returncode, p.stderr)
        record = json.loads((target / "analysis-status.json").read_bytes())
        assert record["exit_code"] == expected and (target / "manifest.yaml").is_file()
        assert not (target / "work").exists() and not (target / "products").exists()
        if expected:
            assert ("SKIP3" if expected == 3 else "FAIL2") in p.stderr
            assert (target / "WARNINGS.md").is_file()
            assert not any(f for f in target.iterdir() if f.name.endswith((".csv", ".tsv", ".var", ".gz", ".bam")))
        results[name] = record
        return target

    caller = args.call_control.resolve()
    manifest = work / "manifest.txt"
    manifest.write_text(str(caller) + "\n")
    observed = case("released-collector", "collect-calls", ["--calls", manifest], 0)
    expected = {}
    for line in caller.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        kind, *values = line.split("\t")
        expected.setdefault(kind.lower(), []).append(values)
    counts = {}
    for key in ("variants", "mismatches", "pyrvsmask", "callvsqpos", "burdens", "coverage", "readbundles"):
        with (observed / (key + ".csv")).open(newline="") as f:
            rows = list(csv.reader(f))
        assert rows[1:] == expected.get(key, []), key
        counts[key] = len(rows) - 1
    assert sum(counts.values()) == 516 and counts["variants"] == 0 and counts["mismatches"] == 1
    report["released_caller_sha256"] = digest(caller)
    report["released_collection_rows"] = counts
    opt = ["--variants", observed / "variants.csv", "--contexts", observed / "pyrvsmask.csv",
           "--burdens", observed / "burdens.csv"]
    zero = case("released-zero-burden", "burden", opt, 0)
    assert (zero / "mut_burden.tsv").is_file() and not (zero / "trint_subs_obs_corrected.tsv").exists()
    assert "Zero unmasked variant" in (zero / "WARNINGS.md").read_text()

    # Positive count control is separate from the negative result in the authors' test.
    contexts = [a + c + b for a in "ACGT" for c in "CT" for b in "ACGT"]
    (work / "variants.csv").write_text("chrom,chromStart,pyrsub,ismasked\n1,5,ACA>A,0\n1,5,ACA>A,0\n")
    (work / "contexts.csv").write_text("pyrcontext,ismasked,count\n" + "".join(f"{c},0,100\n" for c in contexts))
    (work / "burdens.csv").write_text("ismasked,isvariant,count\n0,0,3198\n0,1,2\n")
    (work / "genome.tsv").write_text("".join(f"{c}\t100000\n" for c in contexts))
    pos = case("constructed-positive-burden", "burden", ["--variants", work/"variants.csv", "--contexts", work/"contexts.csv",
               "--burdens", work/"burdens.csv", "--genome-contexts", work/"genome.tsv"], 0)
    def data(name):
        with (pos/name).open() as f:
            return list(csv.reader(f, delimiter="\t"))
    assert len(data("trint_subs_obs_corrected.tsv")) == 97 and len(data("trint_counts_and_ratio2genome.tsv")) == 33
    burden = data("mut_burden.tsv")
    assert [r[0] for r in burden[1:]] == ["observed", "corrected"]
    assert all(float(r[1]) == 2 and float(r[2]) == 3200 and abs(float(r[3]) - 0.000625) < 1e-12
               for r in burden[1:])

    tool = work / "empty-bin"
    tool.mkdir()
    for name, op, opts in [
        ("missing-substitution-runtime", "call-substitutions-original", ["--sites", args.site_control.resolve(), "--runtime-dir", tool]),
        ("missing-workflow-input", "run-original", ["--reference", work/"missing.fa"]),
        ("missing-site-input", "site-table-original", ["--reference", work/"missing.fa", "--region", "1", "--begin", "0", "--end", "1"]),
        ("missing-indel-input", "call-indels-original", ["--sites", args.site_control.resolve(), "--duplex", work/"missing.bam"]),
        ("missing-tag-input", "tag-bundles-original", ["--bam", work/"missing.bam"]),
        ("missing-sample-input", "sample-bundles-original", ["--bam", work/"missing.bam"]),
        ("missing-efficiency-input", "efficiency", ["--duplex", work/"missing.bam"]),
    ]:
        case(name, op, opts, 3)

    (work / "broken.var").write_text("PyrVsMask\tACA\t0\t9\n")
    (work / "broken.txt").write_text("broken.var\n")
    case("interrupted-partition", "collect-calls", ["--calls", work/"broken.txt"], 2)
    (work / "params.tsv").write_text("-bad\t9\n")
    case("bad-option", "call-substitutions-original", ["--sites", args.site_control.resolve(),
         "--parameters", work/"params.tsv", "--runtime-dir", tool], 2)
    xml = sorted(args.junit.glob("TEST-org.jlinalg.cli.NanoSeq*Test.xml"))
    suites = {}
    for f in xml:
        r = ET.parse(f).getroot()
        assert all(int(r.get(k, 0)) == 0 for k in ("errors", "failures", "skipped"))
        suites[r.get("name")] = int(r.get("tests"))
    assert sorted(suites.values()) == [2, 3, 4, 4]
    report.update(status="PASS", local_tests=suites, packaged_cases=results)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "call-control", "site-control", "junit", "work", "output"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--java", default="java")
    args = p.parse_args()
    args.output.write_text(json.dumps(run(args), indent=2) + "\n", encoding="utf-8")
