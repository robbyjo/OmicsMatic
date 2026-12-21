"""Check the R048 Java workflow on public IBD weights and generated BED panels."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import urllib.request

import studies

HERE = Path(__file__).resolve().parent
N = 80
SEED = 1748


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(cmd, folder, code=0):
    p = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=600)
    check(p.returncode == code, (str(cmd[0]), p.returncode, (p.stdout + p.stderr)[-900:]))
    return p


def prepare(refs, pins, scratch):
    for name, v in pins.items():
        path = (refs or scratch) / name
        if not refs:
            with urllib.request.urlopen(v["url"], timeout=180) as src, path.open("xb") as dst:
                shutil.copyfileobj(src, dst)
        check(sha(path) == v["sha256"], "Restore the pinned bytes for " + name)
    return refs or scratch


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sample_files(data):
    # FID and IID remain stable. Override outcomes are deliberately different from the base FAM.
    people = []
    for i in range(N):
        parents = "P00 P01" if i >= 64 else "0 0"
        pheno = -9 if i % 19 == 0 else 1 + (i * 13 % 17 < 7)
        people.append((f"F P{i:02d} {parents} {i % 2 + 1}", pheno))
    for name, content in {
            "panel.fam": [s+" -9" for s, _ in people],
            "outcomes.fam": [f"{s} {p}" for s, p in people],
            "source.fam": [f"S P{i:02d}_orig 0 0 1 {people[i][1]}" for i in reversed(range(N))],
            "keep": [f"F P{i:02d}" for i in reversed(range(N)) if i % 7]}.items():
        (data / name).write_bytes(("\n".join(content)+"\n").encode())


def demo(data):
    sample_files(data)
    (data / "panel.bim").write_bytes(
        b"1 a 0 10 A G\n1 b 0 11 T C\n1 d 0 12 G A\n1 d 0 14 C T\n"
        b"2 x 0 41 T C\n2 y 0 53 C T\n2 z 0 57 T G\n2 u 0 63 C A\n")
    rng = random.Random(711)
    calls = bytearray(rng.randbytes(8*N//4))
    for row in range(8):
        calls[(row+1)*N//4-1] = 0x55  # Four people with no calls at any included marker.
    calls[6*N//4:6*N//4+16] = b"\x55"*16  # No founder calls at z.
    (data / "panel.bed").write_bytes(b"\x6c\x1b\x01"+calls)
    first = b"2 x 41 A C 2\n2 y 53 T C 0.64\n2 z 57 G T -0.01\n2 u 63 C A -0.13\n"
    second = b"1 a 10 A G 0.25\n1 b 11 C T -0.125\n1 d 12 G A 200\n1 absent 12 C A 1\n"
    (data / "chr2").write_bytes(first)
    (data / "chr1").write_bytes(second+b"2 x 41 T C 200\n2 y 53 T C 100\n")
    (data / "parts.tsv").write_bytes(b"weights\nchr2\nchr1\n")
    (data / "wide").write_bytes(first+second)
    with (data / "plain").open("xb") as dst:
        for line in (first+second).splitlines():
            _, k, _, a, _, w = line.split()
            dst.write(b" ".join((k, a, w))+b"\n")


def real_panel(data, file, model):
    sample_files(data)
    wide = model["score"] == "PGS004081"
    rng = random.Random(479932)
    with gzip.open(file, "rt") as src, (data / "panel.bim").open("xb") as bim, \
            (data / "wide").open("xb") as out, (data / "panel.bed").open("xb") as bed:
        table = csv.DictReader((s for s in src if not s.startswith("#")), delimiter="\t")
        bed.write(b"\x6c\x1b\x01")
        n = 0
        for n, row in enumerate(table, 1):
            c, name, pos, a, b, w = (row[k] for k in
                                     ("chr_name", "rsID", "chr_position", "effect_allele", "other_allele", "effect_weight"))
            left, right = (a, b) if n % 2 else (b, a)
            bim.write(f"{c}\t{name}\t0\t{pos}\t{left}\t{right}\n".encode())
            bed.write(rng.randbytes(N//4))
            out.write((f"{c}\t{name}\t{pos}\t{a}\t{b}\t{w}\n" if wide else f"{name}\t{a}\t{w}\n").encode())
        check(n == model["count"], "Weight row count")
    if wide:
        # Use the original unsplit file for the external comparison, 22 ordered inputs for Java.
        with (data / "parts.tsv").open("xb") as parts, (data / "wide").open("rb") as combined:
            parts.write(b"weights\n")
            import itertools
            for number, (key, lines) in enumerate(itertools.groupby(combined, lambda s: int(s.split(b"\t", 1)[0])), 1):
                check(key == number, "Chromosome order")
                name = "chr"+str(number)
                parts.write((name+"\n").encode())
                with (data / name).open("xb") as f:
                    f.writelines(lines)
            check(number == 22, "Chromosome count")
    return "parts" if wide else "plain"


def exercise(a, folder, data, style, weight, expected, use_keep=False, evaluate=True):
    layout = "plain" if style == "plain" else "prs-cs"
    stem = folder / "reference"
    native = folder / "result"
    command = [a.plink, "--bfile", data / "panel", "--fam", data / "outcomes.fam",
               "--memory", "1024", "--threads", "1", "--out", stem]
    args = ["--parts", data / "parts.tsv"] if style == "parts" else ["--weights", data / weight, "--layout", layout]
    if style == "parts":
        args += ["--phenotype-source", data / "source.fam", "--iid-mode", "prefix"]
    else:
        args += ["--fam", data / "outcomes.fam"]
    if use_keep:
        command += ["--keep", data / "keep"]
        args += ["--keep", data / "keep"]
    if evaluate:
        args += ["--evaluate", "true", "--seed", str(SEED)]
    cols = [] if layout == "plain" else ["2", "4", "6"]
    run([*command, "--score", data / weight, *cols, "ignore-dup-ids", "cols=-scoreavgs,+scoresums"], folder)
    run([a.java, "-Xmx2g", "-Djava.io.tmpdir=" + str(folder), "-jar", a.jar, "plink-tools", "--task",
         "score2", "--bfile", data / "panel", *args, "--out", native, "--no-config", "--no-log"], folder)
    original = rows(stem.with_suffix(".sscore"))
    scored = rows(native / "scores.tsv")
    projection = rows(native / "score-input.tsv")
    check(len(scored) == len(original) == len(projection) == (68 if use_keep else N), "Sample count")
    largest = 0
    for pl, j, pr in zip(original, scored, projection, strict=True):
        check(pl["#FID"] == j["FID"] and all(pl[k] == j[k] for k in ("IID", "PHENO1", "ALLELE_CT")),
              ("Family, phenotype or count", pl, j))
        check(float(pl["NAMED_ALLELE_DOSAGE_SUM"]) == float(j["NAMED_ALLELE_DOSAGE_SUM"]), "Named copies")
        x, y = float(pl["SCORE1_SUM"]), float(j["SCORE1_SUM"])
        largest = max(largest, abs(x-y))
        check(pr["IID"] == pl["IID"] and pr["PHENO1"] == pl["PHENO1"]
              and float(pr["SCORE1_SUM"]) == x, ("PLINK projection", pr, pl))
        check((j["status"] == "NO_CALLS") == (int(pl["ALLELE_CT"]) == 0), "Uncalled status")
    with (native / "variants.tsv").open("rb") as f:
        next(f)
        n = sum(b"\tSCORED\t" in s for s in f)
    check(n == expected, (n, expected))
    if n < 10:
        statuses = sorted(s["status"] for s in rows(native / "variants.tsv"))
        check(statuses == sorted(["SCORED"]*5 + ["DUPLICATE_BIM", "ABSENT", "ALLELE_MISMATCH"]
                                 + (["DUPLICATE_WEIGHT"]*2 if style == "parts" else [])), statuses)
    details = dict(used=n, profiles=len(scored), max_abs_full_vs_printed=largest)
    if evaluate:
        run([a.rscript, "--vanilla", HERE / "compare.R", stem.with_suffix(".sscore"),
             str(SEED), folder / "stats.tsv"], folder)
        oracle, = rows(folder / "stats.tsv")
        measured, = rows(native / "evaluation.tsv")
        diffs = {}
        check(oracle.keys() == measured.keys(), "Evaluation columns")
        for k, v in oracle.items():
            if k == "direction" or v == "NA":
                check(measured[k] == v, (k, measured[k], v))
            else:
                diffs[k] = abs(float(v)-float(measured[k]))
                check(diffs[k] < 1e-10, (k, measured[k], v))
        details.update(max_abs_vs_R=max(diffs.values()), direction=measured["direction"])
    return details, {p.name: sha(p) for p in native.glob("*.tsv")}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "rscript", "plink", "jar", "refs", "out", "examples"):
        p.add_argument("--"+name, type=Path, required=name not in ("refs", "examples"))
    a = p.parse_args()
    for name in ("java", "rscript", "plink", "jar"):
        setattr(a, name, getattr(a, name).resolve(strict=True))
    pins = json.loads((HERE / "references.json").read_text(encoding="utf-8"))
    check(sha(a.plink) == pins["plink"]["exe"], "Use the pinned PLINK 2 executable")
    report = dict(jar_sha256=sha(a.jar), plink_sha256=sha(a.plink), synthetic_genotypes=True,
                  cases={}, products={}, benchmarks={})
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch).resolve()
        refs = prepare(a.refs, pins["sources"], root)
        report["study"] = studies.audit(refs)
        source = (refs / "correlator.R").read_text()
        check(all(s in source for s in ("N=1000", "replace=T", "cor.test(", "roc(category, prediction)",
                                         "ci(roc_obj)")), "Review the original correlator")
        data = root / "data"
        data.mkdir()
        demo(data)
        report["inputs"] = {p.name: sha(p) for p in data.iterdir()}
        for label, layout, weight in [("combined", "parts", "wide"), ("subset", "single", "wide"),
                                      ("plain", "plain", "plain")]:
            d = root / label
            d.mkdir()
            result, products = exercise(a, d, data, layout, weight, 5,
                                        use_keep=label == "subset", evaluate=label != "plain")
            report["cases"][label] = result
            report["products"][label] = products
        if a.examples:
            shutil.copytree(data, a.examples)
        for name, model in pins["sources"].items():
            if "score" not in model:
                continue
            d = root / model["score"]
            (d / "data").mkdir(parents=True)
            style = real_panel(d / "data", refs / name, model)
            result, _ = exercise(a, d, d / "data", style, "wide", model["count"])
            report["benchmarks"][model["score"]] = result
    check(len(report["benchmarks"]) == 2, "Missing public model")
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
