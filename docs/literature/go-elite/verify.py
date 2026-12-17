"""Compare a packaged command against the pinned AltAnalyze GO-Elite ontology functions."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import types

PIN = "0c9d88eca954d50f77978b3352b71134d24cd43d534054f24df95046b87e5e47"
HEADER = ("Ontology-ID\tOntology Name\tOntology Type\tNumber Changed\tNumber Measured\tNumber in Ontology"
          "\tPercent Changed\tPercent Present\tZ Score\tPermuteP\tAdjustedP")


def check(test, detail):
    if not test:
        raise ValueError(detail)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def reference(source):
    # Only execute the reviewed functions from the exact parent repository revision.
    raw = source.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == PIN, "Restore the pinned GO_Elite.py from the guide")
    lines = raw.decode("latin1").splitlines()
    code = "\n".join(lines[172:188] + lines[252:688]) + "\n"
    # The original is Python 2. Update only print syntax and universal-newline mode.
    code = code.replace("except Exception: print print_out", "except Exception: print(print_out)")
    code = code.replace("print print_out; print t; print 'Please correct and re-run'",
                        "print(print_out, t, 'Please correct and re-run')")
    code = code.replace("print 'error, no filter method selected!!'", "print('error, no filter method selected!!')")
    code = code.replace("open(fn,'rU')", "open(fn,'r')")
    env = dict(math=math, filepath=str, cleanUpLine=lambda x: x.rstrip("\n\r").replace('"', ''),
               species_codes={"Human": "Hs"}, species_list=["Human"], string=types.SimpleNamespace(split=str.split),
               unique=types.SimpleNamespace(unique=lambda seq: list(dict.fromkeys(seq))),
               enrichment_type="ORA", exclude_related="yes")
    exec(compile(code, "GO_Elite.py", "exec"), env)
    return env


def compare(env, path, index, method):
    env.update(filter_method="gene number" if method == "gene" else method, full_path_db=index,
               z_threshold=1.96, p_val_threshold=0.05, change_threshold=2, max_member_count=100000)
    imported = env["importMAPPFinderResults"](path)
    scores = imported[2]
    tree, paths = env["buildOrderedTree"](scores)
    high = env["link_score_to_all_paths"](paths, scores)
    low = env["calculate_score_for_children"](tree, scores)
    collapsed = env["collapse_tree"](high, low, tree)
    retained = env["link_goid"](collapsed, scores, paths)
    ordered = sorted(retained, key=lambda go: (imported[5][go].ZScore(), go), reverse=True)
    return [imported[3][go].strip().split("\t") for go in ordered], imported[5]


def fixture(work, seed=30709, roots=120):
    rng = random.Random(seed)
    index = defaultdict(list)
    rows = []
    number = 0

    def add(path, z, changed, p=0.003, members=200):
        nonlocal number
        number += 1
        go = f"GO:{number:07d}"
        index[go].append(path)
        rows.append([go, f"Synthetic {number}", "biological_process", changed, 80, members, 10, 40, z, p, 0.98])
        return go

    # A dominant parent excludes a child on its other path. Two secondary branches are independent.
    add((1,), 7, 20)
    cross = add((1, 1), 5, 17)
    index[cross].append((2, 1))
    add((1, 3), 6.9, 10)
    add((2,), 4, 9)
    add((3,), 2.1, 8)
    add((3, 1), 3.5, 7)
    add((3, 1, 1), 4, 6)
    add((3, 4), 2.7, 5)
    add((4,), 2.6, 5)
    add((4, 1), 4.1, 8)
    add((4, 1, 1), 4.1, 8)
    for i, fields in enumerate([(1.96, 10), (3, 2), (5, 4, 0.05), (4, 4, 0.04, 100001),
                                (2, 3, 0.049, 100000), (0.5, 0)]):
        add((5, i), *fields)

    for root in range(10, 10 + roots):
        branches = [(root,)]
        for _ in range(rng.randrange(12, 45)):
            path = rng.choice(branches)
            branches.append(path + (len(branches),))
        for path in branches:
            add(path, rng.choice([1.96, 2.5, 3, 4, 4, 6, 7]), rng.randrange(1, 18))
    nodes = [go for go in index if index[go][0][0] >= 10]
    old = {go: index[go][0] for go in nodes}
    for i in range(300):
        child = rng.choice(nodes)
        pg = rng.choice(nodes)
        if old[child][0] > old[pg][0]:
            branch = old[child]
            for go, path in old.items():
                if path[:len(branch)] == branch:
                    index[go].append(old[pg] + (90000+i,) + path[len(branch):])
    # Permute both inputs independently. A child may precede its ancestors.
    rng.shuffle(rows)
    paths = [(".".join(map(str, path)), go) for go in index for path in index[go]]
    rng.shuffle(paths)
    with (work / "terms.tsv").open("x", newline="") as f:
        f.write("GO-Elite ORA Results\nHuman\n\n" + HEADER + "\n")
        csv.writer(f, delimiter="\t").writerows(rows)
    with (work / "paths.tsv").open("x", newline="") as f:
        f.write("Path\tontology_id\n")
        csv.writer(f, delimiter="\t").writerows(paths)
    ordered_index = defaultdict(list)
    for path, go in paths:
        ordered_index[go].append(tuple(map(int, path.split("."))))
    return ordered_index


def main():
    parser = argparse.ArgumentParser()
    for arg in ("source", "work", "java", "jar", "receipt"):
        parser.add_argument("--" + arg, required=True, type=Path)
    opt = parser.parse_args()
    work = opt.work.resolve()
    work.mkdir()
    jar = opt.jar.resolve()
    env = reference(opt.source / "GO_Elite.py")
    report = dict(jar_sha256=digest(jar), source_sha256=PIN, input_terms=0, paths=0,
                  fixture="synthetic", ordered_rows=Counter(), checks={})

    def run(case, expected, *args):
        out = current / case
        p = subprocess.run([opt.java.resolve(), "-jar", jar, "go-elite", "prune", "--terms", terms,
                            "--paths", paths, "--out", out, *args, "--no-log", "--no-config"],
                           cwd=work, capture_output=True, timeout=120)
        check(p.returncode == expected, (case, p.returncode, p.stderr[-500:]))
        check(json.loads((out / "analysis-status.json").read_bytes())["exit_code"] == expected, case)
        if expected:
            check(not list(out.glob("*.tsv")), "partial result")
            check(("FAIL2" if expected == 2 else "SKIP3") in (out / "WARNINGS.md").read_text(), case)
        return out

    for seed in (30709, 2631, 10677, 4891):
        current = work / str(seed)
        current.mkdir()
        idx = fixture(current, seed)
        terms, paths = current / "terms.tsv", current / "paths.tsv"
        report["input_terms"] += len(idx)
        report["paths"] += sum(map(len, idx.values()))
        report["checks"][seed] = {}
        for method in ("z-score", "gene", "combination"):
            expected, passing = compare(env, terms, idx, method)
            result = run(method, 0, "--method", method)
            with (result / "elite.tsv").open(newline="") as f:
                actual = list(csv.reader(f, delimiter="\t"))
            check(actual[0] == HEADER.split("\t"), "elite header")
            check(actual[1:] == expected, (method, len(actual)-1, len(expected),
                                          list({r[0] for r in actual[1:]} ^ {r[0] for r in expected})[:8]))
            with (result / "decisions.tsv").open(newline="") as f:
                audit = list(csv.DictReader(f, delimiter="\t"))
            check(len(audit) == len(idx), "audit coverage")
            decisions = Counter(r["decision"] for r in audit)
            check({r["ontology_id"] for r in audit if r["decision"] == "elite"} == {r[0] for r in expected}, method)
            check({r["ontology_id"] for r in audit if r["decision"] in ("elite", "pruned", "excluded_related")}
                  == set(passing), "passing terms")
            report["ordered_rows"][method] += len(expected)
            report["checks"][seed][method] = dict(ordered_rows=len(expected), decisions=decisions,
                                                 sha256=digest(result / "elite.tsv"))
    run("invalid", 2, "--max-p", "NaN")
    paths = work / "missing-index"
    run("missing", 3)
    report["exit_checks"] = dict(invalid_probability=2, missing_index=3)
    with opt.receipt.open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
