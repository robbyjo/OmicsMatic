"""Compare native profiles against pinned PLINK 1.9 on synthetic genotypes only."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import tempfile
import urllib.request

import controls
import studies
from controls import _check, _profile, _run, _tool

HERE = Path(__file__).resolve().parent
N = 32


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs(pins, supplied, scratch):
    directory = supplied or scratch
    for name, r in pins.items():
        path = directory / name
        if not supplied:
            with urllib.request.urlopen(r["url"], timeout=120) as src, path.open("xb") as dst:
                shutil.copyfileobj(src, dst)
        _check(sha(path) == r["sha256"], ("Restore pinned bytes for", name))
    return directory


def panel(directory, path, count):
    """Coordinates and effect weights are public. Sample data and missing alleles are simulated."""
    directory.mkdir()
    # Group by chromosome for the original reader. Preserve within-chromosome source order.
    segments = [bytearray() for _ in range(23)]
    with gzip.open(path, "rt", encoding="utf-8") as f, (directory / "weights.tsv").open("xb") as w:
        rows = csv.DictReader((s for s in f if not s.startswith("#")), delimiter="\t")
        n = 0
        for n, r in enumerate(rows, 1):
            chrom, bp, a = r["chr_name"], r["chr_position"], r["effect_allele"]
            b = r.get("other_allele", "A" if a != "A" else "C")
            _check(a in set("ACGT") and b in set("ACGT") and a != b and 1 <= int(chrom) <= 22, n)
            key = chrom + ":" + bp
            left, right = (a, b) if n % 2 else (b, a)
            segments[int(chrom)].extend(f"{chrom}\t{key}\t0\t{bp}\t{left}\t{right}\n".encode())
            w.write((key + "\t" + a + "\t" + r["effect_weight"] + "\n").encode())
        _check(n == count, path.name)
    with (directory / "panel.bim").open("xb") as f:
        f.writelines(segments)
    # Uniform random two-bit calls, including missing. No study samples.
    rng = random.Random(480049)
    with (directory / "panel.bed").open("xb") as f:
        f.write(b"\x6c\x1b\x01")
        for start in range(0, count, 65536):
            f.write(rng.randbytes(min(65536, count - start) * (N // 4)))
    controls._write(directory / "panel.fam", [("SYN", f"P{i:02d}", 0, 0, 1+i%2, -9) for i in range(N)])


def run_native(cmd, data, dest, args):
    _run([*cmd, "--bfile", str(data / "panel"), *args, "--out", str(dest)], data.parent)
    return {f.name: sha(f) for f in dest.glob("*.tsv")}


def original(plink, data, dest, weights, columns, flags):
    _run([plink, "--bfile", str(data / "panel"), "--score", str(data / weights),
          *columns, *flags, "--memory", "256", "--threads", "1", "--out", str(dest)], data.parent)
    return _profile(dest.with_suffix(".profile"), False)


def compare(reference, native, metric, n):
    _check(len(reference) == N and reference.keys() == native.keys(), "Different FID/IID")
    worst = 0
    for key, r in reference.items():
        s = native[key]
        _check(s["status"] == "SCORED" and int(s["DENOM"]) == 2*n, "DENOM")
        _check(all(int(s[k]) == int(r[k]) for k in ("CNT", "CNT2")), "CNT or CNT2")
        a, b = float(s[metric]), float(r[metric])
        # PLINK .profile is rounded to six significant digits.
        unit = 10 ** (math.floor(math.log10(abs(b))) - 5) if b else 0
        _check(math.isfinite(a) and abs(a-b) <= unit / 2 + 1e-10, (key, a, b))
        worst = max(worst, abs(a-b))
    return dict(profiles=N, variants=n, metric=metric, max_abs_error_vs_printed=worst)


def benchmark(plink, cmd, directory, source, n, report, example):
    data = directory / "data"
    panel(data, source, n)
    avg = original(plink, data, directory / "plink", "weights.tsv", "123", [])
    products = {}
    products["average"] = run_native(cmd, data, directory / "average", ["--weights", str(data / "weights.tsv")])
    dest = directory / "average"
    with (dest / "variants.tsv").open("rb") as f:
        next(f)
        checked = sum(b"\tSCORED\t" in row for row in f)
        _check(checked == n, ("SCORED", checked, n))
    result = compare(avg, _profile(dest / "scores.tsv", True), "SCORE", n)
    if n == 66:
        with (data / "weights.tsv").open() as f:
            wide = [[i, k, ".", ea, ".", beta] for i, (k, ea, beta) in enumerate(map(str.split, f))]
        controls._write(data / "wide.tsv", wide)
        controls._write(data / "models.tsv", [["model", "weights", "columns", "header"],
                                               ["simple", "weights.tsv", "1,2,3", "false"],
                                               ["wide", "wide.tsv", "2,4,6", "false"]])
        total = original(plink, data, directory / "total", "weights.tsv", "123", ["sum"])
        other = original(plink, data, directory / "other", "wide.tsv", "246", ["sum"])
        products["weighted"] = run_native(cmd, data, directory / "weighted",
                                          ["--weights", str(data / "wide.tsv"), "--columns", "2,4,6", "--mode", "sum"])
        products["batch"] = run_native(cmd, data, directory / "batch",
                                       ["--models", str(data / "models.tsv"), "--mode", "sum"])
        report["sum"] = compare(other, _profile(directory / "weighted/scores.tsv", True), "SCORESUM", n)
        with (directory / "batch/scores.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        _check(len(rows) == 2*N, "batch size")
        for tag, expected in [("simple", total), ("wide", other)]:
            native = {(r["FID"], r["IID"]): r for r in rows if r["model"] == tag}
            report[tag] = compare(expected, native, "SCORESUM", n)
        report["products"] = products
        report["inputs"] = {p.name: sha(p) for p in data.iterdir()}
        if example:
            shutil.copytree(data, example)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, help="Offline directory of all pinned evidence and scoring files")
    parser.add_argument("--plink", required=True, type=Path, help="Explicit path to a pinned genetics executable")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--examples", type=Path, help="New private directory for the small worked example")
    args = parser.parse_args()
    pins = json.loads((HERE / "references.json").read_text())
    plink = str(args.plink.resolve(strict=True))
    exe_sha = sha(Path(plink))
    _check(exe_sha in {r["exe"] for r in pins["software"]}, "Supply a pinned PLINK 1.9 executable")
    java, jar = _tool(args.java), args.jar.resolve(strict=True)
    report = dict(jar_sha256=sha(jar), plink_sha256=exe_sha, synthetic_genotypes=True, benchmarks={})
    with tempfile.TemporaryDirectory() as root:
        root = Path(root).resolve()
        refs = inputs(pins["sources"], args.refs, root)
        report["studies"] = studies.audit(refs)
        (root / "controls").mkdir()
        report["controls"] = controls.verify(java, jar, plink, root / "controls")
        cmd = [java, "-Xmx2g", "-Djava.io.tmpdir=" + str(root), "-jar", str(jar),
               "plink-tools", "--task", "score", "--no-config", "--no-log"]
        for name, r in pins["sources"].items():
            if "score" in r:
                work = root / r["score"]
                work.mkdir()
                report["benchmarks"][r["score"]] = benchmark(
                    plink, cmd, work, refs / name, r["count"], report, args.examples)
    _check(len(report["benchmarks"]) == 3 and "products" in report, "Incomplete benchmark set")
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
