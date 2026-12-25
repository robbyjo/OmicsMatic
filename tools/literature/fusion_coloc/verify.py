"""Exercise the Java FUSION/COLOC command against original software and archived synthetic inputs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RES = ROOT / "src/main/resources/org/jlinalg/omics/fusion-9346c122/original"
FIXTURE = ROOT / "docs/literature/fusion-workflow-qualification"
PROFILES = {"standard": "packaged/coloc-w21", "effects": "packaged/beta-se-w21",
            "threshold": "rounding/run"}
POST = ["PP" + str(i) for i in range(5)]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def unpack(target, profile):
    files = json.loads((FIXTURE / "EVIDENCE.json").read_text(encoding="utf-8"))["files"]
    prefix = profile + "/inputs/"
    with zipfile.ZipFile(FIXTURE / "evidence.zip") as archive:
        def data(key):
            record = files[key]
            content = archive.read("objects/" + record["sha256"])
            assert hashlib.sha256(content).hexdigest() == record["sha256"]
            return content
        for key in files:
            if key.startswith(prefix):
                p = (target / "inputs" / key[len(prefix):]).resolve()
                assert p.is_relative_to(target / "inputs")
                p.parent.mkdir(exist_ok=True, parents=True)
                p.write_bytes(data(key))
        (target / "stored.tsv").write_bytes(data(profile + "/admitted/out/result"))
        flags = json.loads(data(profile + "/worker/original-arguments.json"))
    return dict(zip(flags[::2], flags[1::2], strict=True))


def run(command, path, log, expected=0):
    with (path / log).open("wb") as stream:
        status = subprocess.run(list(map(str, command)), stdout=stream, stderr=subprocess.STDOUT, cwd=path)
    if status.returncode != expected:
        raise RuntimeError((path / log).read_text(encoding="utf8", errors="replace")[-1400:])


def args(opts):
    return [v for pair in opts.items() for v in pair]


def compare(d, name):
    rows = read(d / "fit/results.tsv")
    upstream = read(d / "out/result")
    raw = read(d / "unrounded.tsv")
    stored = read(d / "stored.tsv") if name in PROFILES else None
    assert len(rows) == len(raw) == len(upstream) == 3
    errors = []
    missing = rounded = 0

    def numeric(x, y):
        nonlocal missing
        if y.strip() == "NA":
            assert x == "NA", (name, x, y)
            missing += 1
        else:
            diff = abs(float(x) - float(y))
            assert math.isfinite(diff) and diff <= 1e-10, (name, x, y)
            errors.append(diff)

    for k, (row, parsed, control) in enumerate(zip(rows, upstream, raw, strict=True)):
        assert row["ID"] == control["ID"] == parsed["ID"].strip()
        assert row["MODEL"] == parsed["MODEL"].strip()
        if stored is not None:
            for col in ["ID", "TWAS.Z", "TWAS.P", "MODEL", *["COLOC." + p for p in POST]]:
                assert parsed[col].strip() == stored[k][col].strip(), (name, col)
        for col in ["TWAS.Z", "TWAS.P", *["RAW." + p for p in POST]]:
            numeric(row[col], control[col])
        for col in POST:
            cell = parsed["COLOC." + col].strip()
            if cell == "NA":
                assert row[col] == "NA"
                missing += 1
            else:
                assert float(row[col]) == float(cell)
                rounded += 1
    if name == "threshold":
        assert rows[-1]["STATUS"] == "ABOVE_THRESHOLD" and float(rows[-1]["TWAS.P"]) >= 0.01392398923857497
    if name == "imputed":
        assert all(r["MISSING.Z"] == "1" and r["STATUS"] == "OK" for r in rows)
    if name == "missing_effect":
        assert all(r["STATUS"] == "MISSING_GWAS_EFFECT" for r in rows)
    snps = {(v["ID"], v["SNP"]): v for v in read(d / "fit/variants.tsv")}
    assert len(snps) == 36
    expected = read(d / "snps.tsv") if (d / "snps.tsv").is_file() else []
    assert len(expected) == 12 * sum(r["STATUS"] == "OK" for r in rows)
    for v in expected:
        observed = snps[v["ID"], v["SNP"]]
        for a, b in [("Z.USED", "Z"), ("EQTL.Z", "q"), ("SNP.PP.H4", "shared")]:
            numeric(observed[a], v[b])
    return dict(rows=len(rows), status=[r["STATUS"] for r in rows], rounded_fields=rounded,
                numeric=len(errors), max_error=max(errors), missing_fields=missing,
                stored_comparison=stored is not None, variant_rows_checked=len(expected),
                outputs={f: hashlib.sha256((d / "fit" / f).read_bytes()).hexdigest()
                         for f in ["results.tsv", "variants.tsv"]})


def check(work, jar, java, rscript, name):
    target = work / name
    profile = PROFILES.get(name, PROFILES["effects" if name in {"flip", "missing_effect"} else "standard"])
    command = unpack(target, profile)
    d = target / "worker"
    (d / "out").mkdir(parents=True)
    (d / "utils").mkdir()
    (d / ".here").touch()
    for filename, digest in [("FUSION.assoc_test.R", "ef448b0d1fb7ebebbcf7d7475393b46c42fde8a6c3b7dc5ea0dae6974db1c4ea"),
                             ("utils/plink_utils.R", "422a0773ad9be478d28ba6c106fd1439fa738dd6d0c7e98ec6f8fa853d716216")]:
        assert hashlib.sha256((RES / filename).read_bytes()).hexdigest() == digest
        shutil.copyfile(RES / filename, d / filename)
    shutil.copyfile(target / "stored.tsv", d / "stored.tsv")
    if name == "top1":
        command["--force_model"] = "top1"
    if name in {"flip", "imputed", "missing_effect"}:
        path = target / "inputs/sumstats"
        tab = [line.split() for line in path.read_text().splitlines()]
        if name == "flip":
            for line in tab[1::2]:
                line[1], line[2] = line[2], line[1]
                for key in ("Z", "BETA"):
                    i = tab[0].index(key)
                    line[i] = str(-float(line[i]))
        else:
            tab[4][tab[0].index("Z" if name == "imputed" else "SE")] = "NA"
        path.write_text("".join("\t".join(r) + "\n" for r in tab))
    prepare = {k: v for k, v in command.items() if k not in {"--coloc_P", "--GWASN"}}
    prepare["--out"] = "prepared"
    run([rscript, "--vanilla", HERE / "prepare.R", *args(prepare)], d, "prepare.log")
    run([rscript, "--vanilla", HERE / "reference.R", *args(command)], d, "reference.log")
    native = [java, "-jar", jar, "fusion-tools", "coloc", "--models", "prepared/models.tsv",
              "--coloc-p", command["--coloc_P"]]
    if "--GWASN" in command:
        native.extend(["--gwas-n", command["--GWASN"]])
    run([*native, "--out", "fit"], d, "native.log")
    result = compare(d, name)
    if name == "standard":
        run([*native, "--out", "invalid", "--max-impute", "2"], d, "invalid.log", 2)
        run([*native[:5], "--models", "absent.tsv", "--coloc-p", "1", "--gwas-n", "10000",
             "--out", "skipped"], d, "skipped.log", 3)
        for folder, code in [("invalid", 2), ("skipped", 3)]:
            assert json.loads((d / folder / "analysis-status.json").read_text())["exit_code"] == code
            assert not list((d / folder).glob("*.tsv"))
            assert (d / folder / "WARNINGS.md").is_file()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    opts = parser.parse_args()
    base = opts.work.resolve()
    base.mkdir()
    results = {}
    for profile in [*PROFILES, "top1", "flip", "imputed", "missing_effect"]:
        results[profile] = check(base, opts.jar.resolve(), opts.java, opts.rscript, profile)
        print(profile, results[profile]["max_error"], flush=True)
    assert results["effects"]["outputs"] == results["flip"]["outputs"]
    (base / "comparison.json").write_text(json.dumps(results, indent=2) + "\n")
