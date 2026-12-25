"""Compare the packaged command with direct iC10 on synthetic inputs. See docs/literature/ic10.md."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile


CASES = {
    "segments": "--cn segments.tsv",
    "gene": "--cn gene.tsv --cn-format gene",
    "expression": "--expression expression.tsv --normalize scale --seed 13",
    "probe": "--expression probe.tsv --expression-format probe",
    "paired": "--cn segments.tsv --expression expression.tsv --ref hg38",
    "overlap": "--cn gene.tsv --cn-format gene --expression incomplete.tsv --samples intersection",
}
BOOK = "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888"


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def compare_matrix(left, right, start):
    a, b = table(left), table(right)
    assert len(a) == len(b) > 1
    if start == 2:
        assert a[0] == ["sample", "intclust"] + [str(i) for i in range(1, 11)]
        assert b[0] == ["sample", "intclust"] + ["p" + str(i) for i in range(1, 11)]
    else:
        assert a[0] == b[0], (left, a[0][:4], b[0][:4])
    biggest = 0
    for x, y in zip(a[1:], b[1:]):
        assert len(x) == len(y) == len(a[0]) and x[:start] == y[:start], (left, x[:start], y[:start])
        for m, n in zip(x[start:], y[start:]):
            delta = abs(float(m) - float(n))
            assert math.isfinite(delta) and delta <= 1e-12, (left, m, n)
            biggest = max(delta, biggest)
    return dict(rows=len(a)-1, values=(len(a)-1)*(len(a[0])-start), max_abs_difference=biggest)


def run(args, folder):
    def invoke(name, flags, expected=0):
        dest = folder / name
        cmd = [args.java, "-jar", str(args.jar), "ic10", *flags, "--out", str(dest)]
        p = subprocess.run(cmd, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           timeout=600, text=True, errors="replace")
        assert p.returncode == expected, (name, p.stdout[-900:])
        assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == expected
        if expected:
            word = "FAIL2" if expected == 2 else "SKIP3"
            assert word in p.stdout and word in (dest / "WARNINGS.md").read_text(encoding="utf8")
            assert not any((dest / f).exists() for f in ("predictions.tsv", "model.tsv", "centroids.tsv", "fitted.tsv"))
        return dest

    subprocess.run([args.rscript, "--vanilla", str(Path(__file__).with_name("reference.R").resolve())],
                   cwd=folder, check=True, timeout=600)
    result = {}
    common = ["--rscript", args.rscript, "--version", args.version]
    for name, spec in CASES.items():
        print(name, flush=True)
        dest = invoke(name, common + spec.split())
        versions = dict(table(dest / "versions.tsv")[1:])
        assert versions["iC10"] == args.version
        assert result.setdefault("versions", versions) == versions
        fields = {}
        for f, out, start in [("pred", "predictions", 2), ("fitted", "fitted", 1), ("centroids", "centroids", 1)]:
            fields[out] = compare_matrix(folder / (name + "." + f), dest / (out + ".tsv"), start)
        audit = table(dest / "samples.tsv")[1:]
        assert len(audit) == 16 and sum(x[-1] == "NA" for x in audit) == int(name == "overlap")
        predictions = table(dest / "predictions.tsv")[1:]
        for sample, _, _, index in audit:
            if index != "NA":
                assert predictions[int(index)-1][0] == sample
        model = table(dest / "model.tsv")
        fields["model"] = dict(zip(*model))
        assert int(fields["model"]["samples"]) == len(predictions)
        if name in ("gene", "overlap"):
            assert "Duplicate features" in (dest / "WARNINGS.md").read_text(encoding="utf8")
        if name == "overlap":
            assert "Unpaired samples" in (dest / "WARNINGS.md").read_text(encoding="utf8")
        result[name] = fields
    invoke("mismatch", common + CASES["overlap"].split()[:-2], 2)
    invoke("bad_ids", common + ["--expression", "bad.tsv"], 2)
    invoke("bad_values", common + ["--expression", "infinite.tsv"], 2)
    invoke("missing", common + ["--cn", "missing.tsv"], 3)
    other = "2.0.2" if args.version == "2.0.3" else "2.0.3"
    invoke("wrong_release", ["--rscript", args.rscript, "--version", other, "--cn", "segments.tsv"], 3)
    result["checked_exits"] = {"mismatch": 2, "bad_ids": 2, "bad_values": 2, "missing": 3, "wrong_release": 3}
    if args.workbook:
        assert hashlib.sha256(args.workbook.read_bytes()).hexdigest() == BOOK
        dest = invoke("published", ["--published", str(args.workbook)])
        s = table(dest / "published-summary.tsv")
        assert s[1:] == [["ALL", "1364", "1209", "155"], ["P", "904", "810", "94"], ["R", "460", "399", "61"]], s
        counts = table(dest / "published-counts.tsv")
        assert len(counts) == 199
        total = {(a, b): int(k) for r, a, b, k in counts[1:] if r == "ALL"}
        by_class = [sum(k for (a, b), k in total.items() if b == str(i)) for i in range(1, 11)]
        assert by_class == [81, 27, 141, 398, 104, 47, 55, 141, 110, 105]
        assert total["NA","NA"] == 155
        result["published"] = dict(workbook_sha256=BOOK, summary=s, assigned=by_class, table=counts[1:])
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--version", choices=["2.0.2","2.0.3"], required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--java", default="java")
    p.add_argument("--workbook", type=Path)
    p.add_argument("--report", type=Path, required=True)
    a = p.parse_args()
    a.jar = a.jar.resolve(strict=True)
    if a.workbook:
        a.workbook = a.workbook.resolve(strict=True)
    assert not a.report.exists()
    with tempfile.TemporaryDirectory() as scratch:
        output = run(a, Path(scratch))
    with a.report.open("x", encoding="utf8") as handle:
        json.dump(output, handle, indent=2, allow_nan=False)
        handle.write("\n")
