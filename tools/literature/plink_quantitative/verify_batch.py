#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare quantitative scan-all and stepwise-all with PLINK 1.9 and base R."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import random
import runpy
import shutil
import sys

HERE = Path(__file__).resolve().parent
qt = runpy.run_path(str(HERE / "verify.py"))
execute, read, table = [qt[k] for k in ("execute", "read", "table")]
COV = qt["COV"]
TRAITS = ["levelA", "levelB", "levelC"]
TRAIT_COV = {"levelA": ["age", "sex", "pc1", "pc2"], "levelB": ["sex", "pc1", "pc2"], "levelC": []}
INITIAL, CONDITIONAL, LIMIT = 5e-8, 1e-6, 6
PLINK_TOL = 5.1e-4  # Rounded --linear reports.
R_TOL = 1e-8
RANK_TOL = 1e-11


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
        return h.hexdigest()


def fixture(work):
    people, ids, fixed = qt["samples"](work)
    raw = (work / "test.bed").read_bytes()

    def call(j, i):
        return (2, None, 1, 0)[(raw[3 + 125*j + i//4] >> (2*(i % 4))) & 3]

    # Add a trait with its own missingness, a distinct strong lead, and a second signal.
    common = [j for j in range(100) if 270 < sum(call(j, i) or 0 for i in range(500)) < 730]
    assert [ids[common[1]], ids[common[0]]] == fixed
    rng = random.Random(175097)
    for i, r in enumerate(people):
        effect = -1.12 * (call(common[3], i) or 0) + .59 * (call(common[2], i) or 0)
        r["levelC"] = "NA" if i % 31 == 0 else math.exp(.7 + effect + .23*r["pc3"] + rng.gauss(0, .55))
    cols = ["fid", "iid", *COV, *TRAITS]
    table(work / "batch.tsv", [cols, *[[r[k] for k in cols] for r in reversed(people)]])
    return people, ids, fixed


def rank_check(folder, reference):
    seen = set()
    total = missing = 0
    worst = 0.0
    for row in read(folder / "transformed.tsv"):
        key = row["fid"], row["iid"]
        assert key not in seen
        seen.add(key)
        for name in TRAITS:
            expected = reference[key][name]
            if expected == "NA":
                assert row[name] == "NA", (name, key)
                missing += 1
            else:
                err = abs(float(row[name])-float(expected))
                assert err <= RANK_TOL, (name, key, err)
                worst = max(worst, err)
                total += 1
    assert seen == reference.keys()
    return dict(scores=total, missing=missing, max_absolute_error=worst)


def mapped_plink(exe, work, people, trait, normalized, fixed, label):
    # Fit the R-transformed phenotype jointly with its own covariates.
    cov = TRAIT_COV[trait]
    keep = [r for r in people if all(r[k] != "NA" for k in [trait, *cov])]
    table(work / "keep", [[r["fid"], r["iid"]] for r in keep])
    table(work / "trait", [[r["fid"], r["iid"], normalized[r["fid"], r["iid"]]] for r in keep])
    table(work / "conditions", [[key] for key in fixed])
    cmd = [exe, "--bfile", "test", "--pheno", "trait", "--keep", "keep", "--allow-no-sex",
           "--condition-list", "conditions", "--memory", "128", "--threads", "1", "--keep-allele-order",
           "--ci", "0.95", "--out", label, "--linear", "hide-covar"]
    if cov:
        table(work / "cov", [["FID", "IID", *cov], *[[r["fid"], r["iid"], *[r[k] for k in cov]] for r in keep]])
        cmd.extend(["--covar", "cov"])
    execute(cmd, work)
    lines = (work / (label + ".assoc.linear")).read_text().splitlines()
    return [dict(zip(lines[0].split(), line.split(), strict=True)) for line in lines[1:]]


def adjusted_check(work):
    expected = read(work / "global.tsv")
    ref = {(r["trait"], r["id"]): r for r in expected}
    assert len(ref) == len(expected) > 0
    errors = defaultdict(float)
    for row in read(work / "mapped" / "adjusted.tsv"):
        key = row["trait"], row["id"]
        target = ref.pop(key)
        for col in ("p", "neg_log10_p", "fdr", "neg_log10_fdr"):
            a, b = float(row[col]), float(target[col])
            err = abs(a-b)
            assert err <= R_TOL, (key, col, a, b)
            if col in ("p", "fdr"):
                assert math.isclose(a, b, rel_tol=R_TOL), (key, col, a, b)
            errors[col] = max(errors[col], err)
    assert not ref
    return dict(reference="R p.adjust, BH", tests=len(expected), max_absolute_error_r=dict(errors))


def compare(args, work, java, rscript):
    people, ids, fixed = fixture(work)
    plink = args.plink1.resolve()
    version = execute([plink, "--version"], work).stdout.strip().splitlines()[0]
    assert "PLINK v1.9" in version, version
    table(work / "map.tsv", [["trait", "covariates"], *[[t, ",".join(TRAIT_COV[t]) or "none"] for t in TRAITS]])
    execute([rscript, "--vanilla", HERE / "batch_reference.R", "prepare"], work)
    matrices = {method: {(x["fid"], x["iid"]): x for x in read(work / (method + ".tsv"))}
                for method in ("midpoint", "blom", "trait-int")}
    complete = {name: sum(all(r[k] != "NA" for k in [name, *COV]) for r in people) for name in TRAITS}
    assert len(set(complete.values())) == len(TRAITS)
    mapped_complete = {name: sum(all(r[k] != "NA" for k in [name, *TRAIT_COV[name]]) for r in people)
                       for name in TRAITS}
    assert mapped_complete["levelB"] == complete["levelB"] + 2
    assert mapped_complete["levelC"] == complete["levelC"] + 2
    jobs = [["label", "trait", "round", "scale", "fixed"]]
    panels, ranked, commands = [], {}, []
    plink_errors = defaultdict(float)
    native = {}
    eligible = {}
    cases = [
        ("adjusted", "scan-all", "log", fixed),
        ("ranked", "scan-all", "midpoint", []),
        ("forward", "stepwise-all", "blom", []),
        ("conditional", "stepwise-all", "midpoint", fixed),
        ("mapped", "scan-all", "trait-int", fixed),
    ]
    for label, model, scale, start in cases:
        mapped = scale == "trait-int"
        norm = scale != "log"
        forward = model == "stepwise-all"
        cmd = ["plink-tools", "--task", "quantitative", "--engine", "native", "--model", model,
               "--cohort", "batch.tsv", "--missing", "exclude", "--covariates", ",".join(COV),
               "--bfile", "test", "--genome-build", "GRCh37",
               "--transform", scale if mapped or not norm else "log-residual-int"]
        if mapped:
            cmd.extend(["--rank-method", "midpoint", "--trait-covariates", "map.tsv", "--adjust", "global-bh"])
        elif norm:
            cmd.extend(["--rank-method", scale])
        if start:
            cmd.extend(["--condition-list", "fixed.txt"])
        if forward:
            cmd.extend(["--initial-p", str(INITIAL), "--conditional-p", str(CONDITIONAL),
                        "--max-steps", str(LIMIT)])
        cmd.extend(["--out", label])
        commands.append(cmd)
        run = execute([java, "-jar", args.jar.resolve(), *cmd], work)
        folder = work / label
        assert "WARNING" in run.stderr and (folder / "WARNINGS.md").is_file()
        counts = read(folder / "traits.tsv")
        assert [r["trait"] for r in counts] == TRAITS
        for r in counts:
            n = (mapped_complete if mapped else complete)[r["trait"]]
            assert (int(r["total"]), int(r["complete"]), int(r["excluded"]), r["status"]) == (
                len(people), n, len(people)-n, "OK")
        if norm:
            ranked[label] = rank_check(folder, matrices[scale])
        else:
            assert not (folder / "transformed.tsv").exists()

        def key(row):
            return row["trait"], int(row["round"])

        rounds = read(folder / "rounds.tsv")
        by_round = {key(x): x for x in rounds}
        assert len(rounds) == len(by_round)
        results, withheld, conditions = defaultdict(list), defaultdict(list), defaultdict(list)
        for row in read(folder / "results.tsv"):
            results[key(row)].append(row)
        for row in read(folder / "issues.tsv"):
            assert row["reason"]
            withheld[key(row)].append(row["variant"])
        for row in read(folder / "conditions.tsv"):
            conditions[key(row)].append((int(row["order"]), row["id"]))
        assert results.keys() == withheld.keys() == by_round.keys()
        assert conditions.keys() <= by_round.keys()
        for trait in TRAITS:
            normalized = {k: v[trait] for k, v in matrices[scale].items()} if norm else None
            selected = start.copy()
            for index in range(1, LIMIT+2):
                # Each reference call sees only this trait's own complete cases and leads.
                output = f"ref-{label}-{trait}-{index}"
                if mapped:
                    original = mapped_plink(plink, work, people, trait, normalized, selected, output)
                else:
                    original = qt["plink"](plink, work, people, trait, normalized, selected, output, False)
                assert [row["SNP"] for row in original] == ids
                ref = {row["SNP"]: row for row in original if row["P"] != "NA"}
                assert ref and not (ref.keys() & set(selected))
                k = trait, index
                status = by_round.pop(k)
                assert conditions[k] == list(enumerate(selected, 1))
                assert int(status["conditions"]) == len(selected)
                bad = set(ids) - set(selected) - ref.keys()
                assert "fixed" in bad and Counter(withheld[k]) == Counter(bad)
                assert int(status["withheld"]) == len(bad)
                rows = results[k]
                predictors = TRAIT_COV[trait] if mapped else ([] if norm else COV)
                npar = len(predictors) + len(selected) + 1
                assert int(status["tested"]) == qt["numeric"](rows, original, False, npar)
                for row in rows:
                    target = ref[row["id"]]
                    assert row["a2"] == "G" and target["TEST"] == "ADD"
                    for col, field in (("beta", "BETA"), ("se", "SE"), ("t", "STAT"), ("p", "P")):
                        x, y = float(row[col]), float(target[field])
                        rel = abs(x-y)/max(abs(x), abs(y), 1e-280)
                        assert rel <= PLINK_TOL, (label, k, row["id"], col, x, y)
                        plink_errors[col] = max(plink_errors[col], rel)
                    native[label, trait, index, row["id"]] = row
                lead = min(ref, key=lambda snp: float(ref[snp]["P"]))
                threshold = CONDITIONAL if selected else INITIAL
                p = float(ref[lead]["P"])
                decision = "SCAN"
                if forward:
                    assert float(status["threshold"]) == threshold
                    decision = "STOP_THRESHOLD" if p >= threshold else ("STEP_LIMIT" if index > LIMIT else "ADD")
                else:
                    assert status["threshold"] == "NA"
                assert status["best"] == lead and status["decision"] == decision, (label, k, status, lead, decision)
                assert math.isclose(float(status["best_p"]), p, rel_tol=PLINK_TOL)
                eligible[label, trait, index] = int(status["eligible"])
                jobs.append([label, trait, index, scale, ",".join(selected) or "-"])
                panels.append(dict(label=label, trait=trait, round=index, conditions=selected.copy(),
                                   eligible=int(status["eligible"]), tested=len(rows), withheld=sorted(bad),
                                   lead=lead, action=decision))
                if decision != "ADD":
                    break
                selected.append(lead)
        assert not by_round

    paths = {name: [x["lead"] for x in panels if x["label"] == "forward" and
                    x["trait"] == name and x["action"] == "ADD"] for name in TRAITS}
    assert len(paths["levelA"]) >= 2 and paths["levelC"] and paths["levelA"][0] != paths["levelC"][0]
    assert len(native) == sum(x["tested"] for x in panels)
    table(work / "panels.tsv", jobs)
    execute([rscript, "--vanilla", HERE / "batch_reference.R", "compare"], work)
    errors = defaultdict(float)
    for row in read(work / "lm.tsv"):
        panel = row["label"], row["trait"], int(row["round"])
        k = (*panel, row["id"])
        actual = native.pop(k)
        assert int(row["eligible"]) == eligible[panel]
        assert (row["n"], row["df"]) == (actual["n"], actual["df"])
        for col in ("beta", "se", "t", "p", "neg_log10_p"):
            a, b = float(actual[col]), float(row[col])
            err = abs(a-b)
            assert err <= R_TOL, (k, col, a, b)
            errors[col] = max(errors[col], err)
    assert not native
    files = [Path(__file__).resolve(), HERE / "batch_reference.R", HERE / "verify.py", qt["HELPER"]]
    global_bh = adjusted_check(work)
    assert global_bh["tests"] == sum(x["tested"] for x in panels if x["label"] == "mapped")
    r_version = execute([rscript, "--version"], work)
    return dict(scope="Synthetic quantitative hard-call regressions. Separate PLINK 1.9 --linear calls per "
                      "trait and round, with base R ranks and full-precision fits. No participant data.",
                runtime=version, plink_sha256=digest(plink),
                rscript=(r_version.stdout or r_version.stderr).strip(), rscript_sha256=digest(Path(rscript)),
                sources={f.parent.name + "/" + f.name: digest(f) for f in files},
                fixture_sha256=qt["ops"]["FIXTURES"], cohort_sha256=digest(work / "batch.tsv"),
                samples=len(people), markers=len(ids), complete=complete, java_runs=len(commands),
                mapped_complete=mapped_complete, global_bh=global_bh, trait_covariates=TRAIT_COV,
                plink_runs=len(panels), tests=sum(x["tested"] for x in panels),
                withheld=sum(len(x["withheld"]) for x in panels), ranked=ranked,
                scores=sum(x["scores"] for x in ranked.values()), max_relative_error_plink=dict(plink_errors),
                max_absolute_error_r=dict(errors), tolerances=dict(plink_relative=PLINK_TOL, r_absolute=R_TOL,
                                                                 rank_absolute=RANK_TOL),
                forward_paths=paths, panels=panels, commands=commands)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--plink1", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    java, rscript = shutil.which(args.java), shutil.which(args.rscript)
    if not java or not rscript or not args.plink1.is_file() or not args.jar.is_file():
        print("SKIP3. Supply local paths to Java, the JAR, Rscript and PLINK 1.9. "
              "Only the reference checks require R and PLINK.", file=sys.stderr)
        return 3
    work = args.work.resolve()
    if work.exists():
        parser.error("Choose a new --work directory.")
    work.mkdir()
    result = compare(args, work, java, rscript)
    (work / "summary.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf8")
    print("Checked", result["tests"], "associations across", result["plink_runs"],
          "PLINK runs and", result["scores"], "R-normalized scores.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
