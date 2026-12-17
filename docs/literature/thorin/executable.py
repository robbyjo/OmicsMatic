"""Full THORIN CLI comparison on synthetic phased panels only. Run without -O."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import runpy
import subprocess


CASES = {"exact": 15000, "mixed": 9800, "above": 15000, "below": 15000}
PROFILES = ("pipeline", "paper")
STATIC = "765b52138e2850d7b7cfc97f44103b0a10131cc8195cedf1324ff76831ba6577"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(directory, *args):
    proc = subprocess.run(args, cwd=directory, capture_output=True, timeout=120)
    if proc.returncode:
        raise RuntimeError((args, (proc.stdout + proc.stderr).decode(errors="replace")[-1500:]))
    return proc.stdout.decode()


def save(path, data):
    with path.open("x", encoding="utf8") as out:
        json.dump(data, out, indent=2)
        out.write("\n")


def table(path):
    with path.open(newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def prepare(folder, fixture):
    folder.mkdir()
    fixture(folder)
    case = folder.name
    if case in ("above", "below"):
        # Both print as 3 with six significant digits. Only one exceeds 3 in float.
        path = folder / "map.txt"
        original = "4500000 1 4.000000\n"
        replacement = "4500000 1 " + ("4.000001" if case == "above" else "3.999999") + "\n"
        data = path.read_text()
        assert original in data
        path.write_text(data.replace(original, replacement))
    if case == "mixed":
        (folder / "groups.txt").write_text("Second G2=D\nBoth G1=B;A G2=D\nFirst G1=B\n")
        (folder / "map.txt").write_text("position rate cM\n1050000 1 1\n1500000 0 1\n9700000 1 8\n")
        for name in ("family", "background"):
            path = folder / (name + ".vcf")
            lines = []
            for line in path.read_text().splitlines():
                if line.startswith("##"):
                    lines.append(line)
                    continue
                fields = line.split("\t")
                if name == "background":
                    fields.pop()  # 62 panel haplotypes
                if line.startswith("#"):
                    lines.append('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">')
                else:
                    if name == "family":
                        fields[2] = "family" + fields[1]
                    fields[8] = "GT:DP"
                    fields[9:] = [gt.replace("0|0", "0/0") + ":8" for gt in fields[9:]]
                    if fields[1] == "1005000":
                        pos = "1002000" if name == "family" else "1003000"
                        lines.append("\t".join(["20", pos, "extra"] + fields[3:]))
                lines.append("\t".join(fields))
            path.write_text("\n".join(lines) + "\n")
    for panel in ("family", "background"):
        for flag, suffix in (("-Ob", ".bcf"), ("-Oz", ".vcf.gz")):
            run(folder, "bcftools", "view", "--no-version", flag, "-o", panel + suffix, panel + ".vcf")
            run(folder, "bcftools", "index", panel + suffix)


def reference(root, source, binary):
    assert sha(binary) == STATIC
    root.mkdir()
    module = runpy.run_path(str(Path(__file__).with_name("verify.py")))
    results = {"revision": module["REV"], "built_sha256": sha(source), "static_sha256": STATIC,
               "bcftools": run(root, "bcftools", "--version").splitlines()[:2]}
    for case, ne in CASES.items():
        folder = root / case
        prepare(folder, module["fixture"])
        reports = {}
        for tag in (*PROFILES, "static"):
            # C++ accepts >= float. Choose the successor of 3f for the strict cutoff.
            threshold = ["--scaffold-cM", "3.000000238418579"] if tag == "paper" else []
            family = "family.bcf" if case == "mixed" else "family.vcf.gz"
            run(folder, binary if tag == "static" else source,
                "-I", family, "-H", "background.bcf", "-M", "map.txt", "-G", "groups.txt",
                "-R", "20", "-T", "1", "--effective-size", str(ne), "-O", tag + ".tsv",
                "--ibd", tag + ".ibd", "--scaffold", tag + ".bcf", *threshold)
            vcf = run(folder, "bcftools", "view", "--no-version", tag + ".bcf")
            (folder / (tag + ".vcf")).write_text(vcf)
            segments = table(folder / (tag + ".ibd"))[1:]
            reports[tag] = dict(segments=len(segments), targets=Counter(r[5] for r in segments),
                                phased=sum(line.count("|") for line in vcf.splitlines() if line.startswith("20\t")))
        for ext in (".ibd", ".tsv"):
            assert table(folder / ("pipeline" + ext)) == table(folder / ("paper" + ext))
        reports["static_same_printed_probabilities"] = (
            table(folder / "pipeline.tsv") == table(folder / "static.tsv"))
        reports["static_same_segments_by_target"] = {
            target: [r for r in table(folder / "static.ibd") if r[5] == target] ==
                    [r for r in table(folder / "pipeline.ibd") if r[5] == target]
            for target in ("Both", "First", "Second")}
        results[case] = reports
    save(root / "reference.json", results)


def vcf(path):
    lines = [line.split("\t") for line in path.read_text().splitlines() if not line.startswith("##")]
    assert lines[0][0] == "#CHROM" and len(lines) == 1802
    return lines[0], lines[1:]


def check_case(folder, dest, profile):
    header, expected = vcf(folder / (profile + ".vcf"))
    actual_header, actual = vcf(dest / "scaffold.vcf")
    assert header == actual_header
    calls = phased = 0
    eligible = set()
    for lhs, rhs in zip(expected, actual, strict=True):
        # The upstream BCF reports QUAL 0. The Java GT-only scaffold uses missing QUAL.
        assert lhs[:5] == rhs[:5] and lhs[6:] == rhs[6:] and rhs[5] == ".", (lhs, rhs)
        for name, gt in zip(header[9:], lhs[9:], strict=True):
            calls += 1
            if "|" in gt:
                eligible.add(name)
                phased += 1

    segments = table(folder / "pipeline.ibd")
    native = table(dest / "segments.tsv")
    assert native[0] == segments[0]
    for lhs, rhs in zip(segments[1:], native[1:], strict=True):
        assert lhs[:4] == rhs[:4] and lhs[5:] == rhs[5:], (lhs, rhs)
        assert float(lhs[4]) == float(format(float(rhs[4]), ".6g")), (lhs, rhs)
    if profile == "pipeline":
        eligible = {r[5] for r in segments[1:] if r[3] in ("A", "B") and float(r[4]) >= 3}
    assert sorted(eligible) == (dest / "scaffolded_samples.txt").read_text().splitlines()

    printed = table(folder / "pipeline.tsv")
    values = {}
    for row in printed[1:]:
        for label, prob in zip(printed[0][4:], row[4:], strict=True):
            values[row[1], label] = float(prob)
    total = len(values)
    assert total == 25214
    error = 0
    for sample, pos, hap, group, prob in table(dest / "probabilities.tsv")[1:]:
        ref = values.pop((pos, f"{sample}_{group}_{hap}"))
        diff = abs(float(prob) - ref)
        assert diff <= 0.0050001, (sample, pos, hap, group, prob, ref)
        error = max(error, diff)
    assert not values and calls == 5403
    return dict(calls=calls, phased=phased, listed=sorted(eligible), segments=len(native)-1,
                probabilities=total, max_error_vs_two_decimals=error)


def compare(root, java, jar, output):
    output.mkdir()
    results = {"jar_sha256": sha(jar), "reference_sha256": sha(root / "reference.json")}
    for case, ne in CASES.items():
        folder = root / case
        results[case] = {}
        for profile in PROFILES:
            dest = output / (case + "-" + profile)
            for mode in ("bcf", "vcf.gz"):
                if mode == "vcf.gz":
                    text = dest.with_name(dest.name + "-text")
                target = dest if mode == "bcf" else text
                run(folder, java, "-jar", jar, "thorin", "map", "--input", "family." + mode,
                    "--unrelated", "background." + mode, "--map", "map.txt", "--groups", "groups.txt",
                    "--effective-size", str(ne), "--chromosome", "20", "--profile", profile,
                    "--scaffold-format", "both" if mode == "bcf" else "vcf",
                    "--out", target, "--no-config", "--no-log")
            for name in ("probabilities.tsv", "segments.tsv", "scaffold.vcf", "scaffolded_samples.txt"):
                assert (text / name).read_bytes() == (dest / name).read_bytes(), name
            assert (dest / "scaffold.bcf.csi").stat().st_size > 0
            results[case][profile] = check_case(folder, dest, profile)
    for case in ("exact", "below", "above"):
        assert ("Both" in results[case]["paper"]["listed"]) == (case == "above")
        assert "Both" in results[case]["pipeline"]["listed"]
    save(output / "comparison.json", results)


def audit(output):
    results = {}
    for case in CASES:
        for profile in PROFILES:
            name = case + "-" + profile
            dest = output / name
            bcf = dest / "scaffold.bcf"
            index = dest / "scaffold.bcf.csi"
            calls = (dest / "scaffold.vcf").read_text().splitlines()
            records = [r for r in calls if not r.startswith("#")]
            samples = next(r.split("\t")[9:] for r in calls if r.startswith("#CHROM"))
            assert run(dest, "bcftools", "query", "-l", bcf).splitlines() == samples
            assert run(dest, "bcftools", "view", "-H", bcf).splitlines() == records
            assert int(run(dest, "bcftools", "index", "-n", bcf)) == len(records) == 1801
            intervals = [(1, 999999), (1000000, 1000000), (1000001, 1004999),
                         (9999999, 10000000), (10000001, 10100000), (1000000, 10000000)]
            intervals += [(start, start + 249999) for start in range(1000000, 10000001, 250000)]
            for lo, hi in intervals:
                expected = [r for r in records if lo <= int(r.split("\t")[1]) <= hi]
                actual = run(dest, "bcftools", "view", "-H", "-r", f"20:{lo}-{hi}", bcf).splitlines()
                assert expected == actual, (name, lo, hi, len(expected), len(actual))
            results[name] = dict(records=len(records), intervals=len(intervals),
                                 bcf_sha256=sha(bcf), csi_sha256=sha(index))
    save(output / "audit.json", results)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the comparison")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("reference", "compare", "audit", "all"))
    for arg in ("root", "source", "static", "java", "jar", "output"):
        parser.add_argument("--" + arg, type=lambda value: Path(value).resolve())
    args = parser.parse_args()
    for step, required, function in (("reference", ("root", "source", "static"), reference),
                                     ("compare", ("root", "java", "jar", "output"), compare),
                                     ("audit", ("output",), audit)):
        if args.step in ("all", step):
            values = [getattr(args, key) for key in required]
            if None in values:
                parser.error(f"{step} requires " + ", ".join("--" + key for key in required))
            function(*values)


if __name__ == "__main__":
    main()
