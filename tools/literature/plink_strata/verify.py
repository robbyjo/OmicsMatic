#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the Java BED models with an explicit local PLINK 2 executable."""
import argparse
import csv
import hashlib
import json
import math
import random
from pathlib import Path
import subprocess
import sys


FIXTURES = {
    "example_3chr.bed": "04e77d32c4c499b2dd5cf8f7845553cb122df13abc874581fdbc037301a090b9",
    "example_3chr.bim": "c583f94b51855dde94c9b99a1a44673c564f3dbe5f7f51940a5e80c890138fe2",
    "example_3chr.fam": "ecce9445d618baf1469c83fcc828cad6212891ddf897f98d354c625696532a33",
    "phenotype.txt": "11cefda9d6dcaf5e4501a484e9943666b06f8d659853537ba1b55a6bc5e28028",
    "phenotype_bin.txt": "1f5878159e0d83290c01ed6d1da7f32dd244585111f1794e75d36ec41cdc3415",
}
PCS = ["pc" + str(i) for i in range(1, 11)]
MODELS = {
    "linear": (["age", *PCS], True, True),
    "logistic": (PCS, True, False),
    "firth-fallback": (["sex", "age", *PCS], False, False),
    "firth": (["age"], False, False),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, records):
    with path.open("w", encoding="utf8", newline="") as out:
        csv.writer(out, delimiter="\t", lineterminator="\n").writerows(records)


def read(path):
    with path.open(encoding="utf8") as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def generate(src, work):
    for name, expected in FIXTURES.items():
        assert digest(src / name) == expected, name
    fam = (src / "example_3chr.fam").read_text().splitlines()
    assert len(fam) == 500
    (work / "test.fam").write_text("\n".join(fam) + "\n")
    qt, bt = [[s.split() for s in (src / file).read_text().splitlines()[1:]]
              for file in ("phenotype.txt", "phenotype_bin.txt")]
    rng = random.Random(11549047)
    people = []
    for i, row in enumerate(fam):
        fid, iid = row.split()[:2]
        assert [fid, iid] == qt[i][:2] == bt[i][:2]
        person = dict(fid=fid, iid=iid, qt=qt[i][2], bt=int(bt[i][2]), sex=i % 2,
                      group="B" if i % 2 else "A", age=rng.randrange(30, 75),
                      bmi=round(rng.uniform(17, 39), 3))
        person.update({pc: round(rng.gauss(0, 1), 6) for pc in PCS})
        people.append(person)
    # D and d are case-only labels in the simulations. Preserve the BED allele
    # order and substitute distinct DNA symbols solely for this test.
    bed = (src / "example_3chr.bed").read_bytes()
    bim = (src / "example_3chr.bim").read_text().splitlines()
    assert len(bed) == 3 + 125 * len(bim)
    packed, variants = bytearray(bed[:3]), []
    for j in range(0, len(bim), 5):
        chrom, name, cm, pos, a1, a2 = bim[j].split()
        assert (a1, a2) == ("D", "d")
        variants.append([chrom, name, cm, pos, "A", "G"])
        block = bytearray(bed[3 + 125*j:3 + 125*(j+1)])
        for i in range(j % 19, 500, 79):
            shift = 2*(i % 4)
            block[i//4] = (block[i//4] & ~(3 << shift)) | (1 << shift)
        packed.extend(block)
    carriers = {i for i, r in enumerate(people) if r["bt"] == 1 and i > 20}
    carriers = set(sorted(carriers)[:24])
    for name, indices in (("sparse", carriers), ("fixed", set())):
        variants.append([chrom, name, 0, int(pos) + len(variants), "A", "G"])
        for i in range(0, 500, 4):
            packed.append(sum((2 if i+k in indices else 3) << (2*k) for k in range(4)))
    (work / "test.bed").write_bytes(packed)
    table(work / "test.bim", variants)
    return people, [v[1] for v in variants]


def cohort(work, people, model):
    cov, grouped, quadratic = MODELS[model]
    header = ["fid", "iid", "phenotype"] + (["group"] if grouped else []) + cov + (["bmi"] if quadratic else [])
    values = []
    for i, r in enumerate(people):
        row = dict(r, phenotype=r["qt"] if model == "linear" else r["bt"], group=r["group"] if grouped else "all")
        if i in (1, 4):
            row["phenotype"] = "NA"
        if i in (2, 7):
            row[cov[-1]] = "NA"
        if i in (6, 9):
            row["bmi"] = "NA"
        values.append(row)
    table(work / (model + ".tsv"), [header, *[[r[c] for c in header] for r in reversed(values)]])
    args = ["plink-tools", "--task", "glm", "--engine", "native", "--bfile", "test", "--cohort", model + ".tsv",
            "--genome-build", "GRCh38", "--covariates", ",".join(cov), "--missing", "exclude", "--model", model]
    if model != "linear":
        args.extend(["--binary-coding", "0/1"])
    if grouped:
        args.extend(["--stratify", "group"])
    if quadratic:
        args.extend(["--adjust-quadratic", "bmi"])
    return values, args + ["--out", model]


def execute(cmd, work, expected=0):
    r = subprocess.run(cmd, cwd=work, capture_output=True, text=True, errors="replace", timeout=300)
    assert r.returncode == expected, (r.returncode, r.stdout[-800:], r.stderr[-800:])
    return r


def upstream(work, plink, people, group, panel, model):
    cov = MODELS[model][0]
    adjust = panel == "quadratic"
    cols = [*cov, "bmi"] if adjust else cov
    selected = [r for r in people if r["group"] == group and
                all(r[k] != "NA" for k in ["phenotype", *cols])]
    table(work / "keep", [[r["fid"], r["iid"]] for r in selected])
    table(work / "trait", [["FID", "IID", "Y"], *[
        [r["fid"], r["iid"], r["phenotype"] if model == "linear" else 1+r["phenotype"]]
        for r in selected]])
    table(work / "cov", [["FID", "IID", *cols, *(["bmi2"] if adjust else [])], *[
        [r["fid"], r["iid"], *[r[k] for k in cols], *([r["bmi"]**2] if adjust else [])] for r in selected]])
    fit = [] if model == "linear" else ["no-firth" if model == "logistic" else model]
    name = model + "-" + group + "-" + panel
    execute([plink, "--bfile", "test", "--keep", "keep", "--pheno", "trait", "--covar", "cov",
             "--covar-variance-standardize", "--vif", "1000", "--max-corr", "0.99999", "--glm",
             "omit-ref", "hide-covar", *fit, "cols=+a1count", "--threads", "1", "--out", name], work)
    path, = work.glob(name + ".Y.glm.*")
    return read(path), len(selected)


def compare(path, original, group, panel, model, ids):
    def select(file):
        values = [r for r in read(path / file) if r["stratum"] == group and r["panel"] == panel]
        indexed = {r["id"]: r for r in values}
        assert len(indexed) == len(values)
        return indexed

    valid, skipped = select("results.tsv"), select("issues.tsv")
    assert not valid.keys() & skipped.keys()
    assert valid.keys() | skipped.keys() == set(ids)
    assert [r["ID"] for r in original] == ids
    errors = {}
    delta = dict.fromkeys(("beta", "se", "stat", "p"), 0.0)
    fallback = 0
    for ref in original:
        key = ref["ID"]
        err = ref["ERRCODE"]
        if err != ".":
            assert key in skipped, (model, key, err)
            assert err in ("CONST_OMITTED_ALLELE", "SEPARATION,ALT1")
            expected = "CONSTANT_OR_DEPENDENT_GENOTYPE" if key == "fixed" else "CHECK_LOGISTIC_FIT_OR_SEPARATION"
            assert skipped[key]["reason"] == expected
            errors[key] = err
            continue
        actual = valid[key]
        assert ref["TEST"] == "ADD"
        assert [actual[c] for c in ("chr", "pos", "a1", "a2", "n", "a1_count")] == [
            ref[c] for c in ("#CHROM", "POS", "A1", "REF", "OBS_CT", "A1_CT")]
        fit = model
        if model == "firth-fallback":
            fit = "logistic" if ref["FIRTH?"] == "N" else "firth-fallback"
            fallback += fit == "firth-fallback"
        assert actual["fit"] == fit
        if model == "linear":
            target = [float(ref[c]) for c in ("BETA", "SE", "T_STAT", "P")]
        else:
            target = [math.log(float(ref["OR"])), *[float(ref[c]) for c in ("LOG(OR)_SE", "Z_STAT", "P")]]
            assert int(actual["cases"]) + int(actual["controls"]) == int(actual["n"])
        for c, v, tol in zip(delta, target, (6e-6, 6e-6, 2e-5, 2e-6)):
            diff = abs(float(actual[c]) - v)
            assert diff <= tol, (model, key, c, diff)
            delta[c] = max(delta[c], diff)
        assert abs(-math.log10(float(actual["p"])) - float(actual["neg_log10_p"])) < 1e-12
    assert len(valid) + len(errors) == len(ids)
    return dict(model=model, group=group, panel=panel, reported=len(valid), withheld=errors,
                fallback=fallback, max_absolute_difference=delta)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable all checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", type=Path, default=Path("java"))
    p.add_argument("--plink2", type=Path, required=True)
    p.add_argument("--work", type=Path, help="New directory for reproducible synthetic inputs and outputs")
    opts = p.parse_args()
    if not opts.plink2.is_file() or not opts.jar.is_file():
        print("SKIP3. Supply paths to a local PLINK 2 executable and a built OmicsMatic JAR. "
              "Only the comparison requires PLINK.", file=sys.stderr)
        return 3
    if opts.work is None:
        p.error("Set --work to a fresh output directory")
    work = opts.work.resolve()
    work.mkdir()
    plink = opts.plink2.resolve()
    java = opts.java.resolve() if opts.java.is_file() else str(opts.java)
    run = [java, "-jar", opts.jar.resolve()]
    src = Path(__file__).resolve().parents[3] / "src/test/resources/regenie"
    people, ids = generate(src, work)
    panels, examples = [], []
    for model in MODELS:
        values, args = cohort(work, people, model)
        examples.append("java -jar omicsmatic.jar " + " ".join(args))
        result = execute([*run, *args], work)
        dest = work / model
        assert "WARNING" in result.stderr and "issues.tsv" in (dest / "WARNINGS.md").read_text()
        assert json.loads((dest / "analysis-status.json").read_text())["status"] == "completed-with-warnings"
        groups = ("A", "B") if MODELS[model][1] else ("all",)
        designs = ("base", "quadratic") if MODELS[model][2] else ("base",)
        counts = read(dest / "panels.tsv")
        assert [(r["stratum"], r["panel"]) for r in counts] == [(g, d) for g in groups for d in designs]
        for r in counts:
            group, panel = r["stratum"], r["panel"]
            refs, n = upstream(work, plink, values, group, panel, model)
            assert int(r["eligible"]) == n
            comparison = compare(dest, refs, group, panel, model, ids)
            comparison["eligible"] = n
            panels.append(comparison)

    exits = []
    for name, option, value, code in (("absent", "--cohort", "missing.tsv", 3),
                                      ("bound", "--maximum-cells", "10", 2),
                                      ("coding", "--binary-coding", "1/2", 2),
                                      ("na", "--missing", "error", 2)):
        cmd = args[:-2]
        if option in cmd:
            cmd[cmd.index(option)+1] = value
        else:
            cmd.extend([option, value])
        r = execute([*run, *cmd, "--out", name], work, code)
        message = "SKIP3" if code == 3 else "FAIL2"
        assert message in r.stderr and message in (work / name / "WARNINGS.md").read_text()
        assert not (work / name / "results.tsv").exists()
        exits.append(r.returncode)
    scores = sum(x["reported"] for x in panels)
    fallback = sum(x["fallback"] for x in panels)
    assert len(panels) == 8 and scores == 805 and fallback == 1
    print(json.dumps(dict(fixtures=FIXTURES, samples=len(people), variants=len(ids), scores=scores,
                          withheld=len(panels)*len(ids)-scores, fallback=fallback, cases=panels,
                          exit_checks=exits, examples=examples), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
