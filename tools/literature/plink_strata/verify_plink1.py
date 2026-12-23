#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the four native base panels independently against PLINK 1.9."""
import argparse
import json
import math
from pathlib import Path
import sys
from verify import MODELS, cohort, execute, generate, read, table


def original19(work, plink, values, model, group):
    cov = MODELS[model][0]
    selected = [r for r in values if r["group"] == group and
                all(r[k] != "NA" for k in ["phenotype", *cov])]
    table(work / "keep19", [[r["fid"], r["iid"]] for r in selected])
    table(work / "trait19", [[r["fid"], r["iid"], r["phenotype"] if model == "linear" else 1+r["phenotype"]]
                             for r in selected])
    table(work / "cov19", [["FID", "IID", *cov], *[
        [r["fid"], r["iid"], *[r[k] for k in cov]] for r in selected]])
    name = "v19-" + model + "-" + group
    execute([plink, "--bfile", "test", "--keep", "keep19", "--pheno", "trait19", "--covar", "cov19",
             "--keep-allele-order", "--allow-no-sex", "--" + model, "hide-covar", "--ci", "0.95",
             "--threads", "1", "--memory", "128", "--out", name], work)
    text = (work / (name + ".assoc." + model)).read_text().splitlines()
    header = text[0].split()
    return [dict(zip(header, line.split(), strict=True)) for line in text[1:]]


def compare(work, plink, values, model, group, ids):
    refs = original19(work, plink, values, model, group)
    assert [r["SNP"] for r in refs] == ids

    def rows(name):
        selected = [r for r in read(work / model / name) if r["stratum"] == group and r["panel"] == "base"]
        result = {r["id"]: r for r in selected}
        assert len(result) == len(selected)
        return result

    valid, missing = rows("results.tsv"), rows("issues.tsv")
    assert not valid.keys() & missing.keys()
    assert valid.keys() | missing.keys() == set(ids)
    delta = dict.fromkeys(("beta", "se", "stat", "p"), 0.0)
    for ref in refs:
        key = ref["SNP"]
        if ref["P"] == "NA":
            assert key in missing, key
            continue
        actual = valid[key]
        assert ref["TEST"] == "ADD" and actual["fit"] == model
        assert [actual[c] for c in ("chr", "pos", "a1", "n")] == [ref[c] for c in ("CHR", "BP", "A1", "NMISS")]
        beta = float(ref["BETA"]) if model == "linear" else math.log(float(ref["OR"]))
        target = [beta, float(ref["SE"]), float(ref["STAT"]), float(ref["P"])]
        for c, v in zip(delta, target):
            diff = abs(float(actual[c]) - v)
            assert diff <= (5.1e-5 if c == "p" else 5.1e-4), (model, key, c, diff)
            delta[c] = max(delta[c], diff)
    return dict(model=model, group=group, panel="base", reported=len(valid), withheld=sorted(missing),
                max_absolute_difference=delta)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization to enable all checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", type=Path, default=Path("java"))
    p.add_argument("--plink1", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    opts = p.parse_args()
    if not opts.plink1.is_file() or not opts.jar.is_file():
        print("SKIP3. Supply the built JAR and a permitted PLINK 1.9 executable for the comparison.", file=sys.stderr)
        return 3
    work = opts.work.resolve()
    work.mkdir()
    java = opts.java.resolve() if opts.java.is_file() else str(opts.java)
    src = Path(__file__).resolve().parents[3] / "src/test/resources/regenie"
    people, ids = generate(src, work)
    panels = []
    for model in ("linear", "logistic"):
        values, args = cohort(work, people, model)
        execute([java, "-jar", opts.jar.resolve(), *args], work)
        for group in ("A", "B"):
            panels.append(compare(work, opts.plink1.resolve(), values, model, group, ids))
    scores = sum(r["reported"] for r in panels)
    assert scores == 401
    print(json.dumps(dict(scores=scores, withheld=4*len(ids)-scores, cases=panels), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
