# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native ADC reports to the pinned R scripts and PLINK on synthetic controls."""
import argparse
import csv
from itertools import product
import json
from pathlib import Path
import shutil

from reference import (RELEASE, SCRIPTS, after01a, check_branch, digest, original, run,
                       screen, sha)

ROOT = Path(__file__).resolve().parents[3]
EX = ROOT / "examples/adc-duplicates"


def table(f):
    with f.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def grid(d):
    """Fully cross birth evidence, form evidence, call-rate order and visit sources."""
    fields = ("pairs.tsv", "missing.tsv", "uds.tsv", "mds.tsv")
    tables = {k: [(EX / k).read_text().splitlines()[0]] for k in fields}
    # Both orders matter in ties and in joins between the two visit tables.
    design = product(("same", "different", "left-na", "right-na", "both-na"),
                     ("1", "-4", "-9"), ("2", "888", "999", "9999"),
                     ((1, 2), (2, 1), (1, 1)), ("UU", "UM", "MU", "MM"))
    for i, (birth, form1, form2, rates, sources) in enumerate(design, 1):
        a, b = f"NACC{i:05d}A", f"NACC{i:05d}B"
        tables["pairs.tsv"].append(f"0\t2_{a}\t0\t10_{b}\t9800\t0\t0\t9800\t1\t1\t1")
        for j, (key, code, prefix) in enumerate(((a, form1, "2"), (b, form2, "10"))):
            month = 888 if birth in ("both-na", ("left-na", "right-na")[j]) else 1
            year = 1940 + (j if birth == "different" else 0)
            tables["missing.tsv"].append(f"0\t{prefix}_{key}\tY\t{rates[j]}\t100\t0.0{rates[j]}")
            info = f"{code}\t1\t{month}\t{year}\t0\t1"
            if sources[j] == "U":
                tables["uds.tsv"].append(f"{key}\t1\t2\t1\t1\t3\t1921\t0\t1")
                tables["uds.tsv"].append(f"{key}\t2\t2\t{info}")
            else:
                tables["mds.tsv"].append(f"{key}\t{info}")
    for key, lines in tables.items():
        (d / key).write_bytes(("\n".join(lines) + "\n").encode())
    return i


def compare(args):
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    root = args.out.resolve()
    root.mkdir(parents=True)
    scripts, meta = original(args, root)
    meta.update(archive_sha256=RELEASE, verifier_sha256=sha(Path(__file__)),
                reference_sha256=sha(Path(__file__).with_name("reference.py")),
                historical_participants_reproduced=False, king_sha256=sha(args.king),
                plink_sha256=sha(args.plink), plink2_sha256=sha(args.plink2),
                plink=run(root, args.plink, "--version").strip(),
                plink2=run(root, args.plink2, "--version").strip())
    cases, comparisons, recovery = {}, {}, {}

    def case(name):
        d = root / name
        (d / "tmp").mkdir(parents=True)
        for s in SCRIPTS:
            (d / s).write_bytes(scripts[s])
        return d

    def native(d, mode, path, *extra, status=0):
        dest = d / mode
        log = run(d, args.java, "-jar", args.jar, "study-stats", "adc-duplicates", "--source", mode,
                  "--input", path, "--out", dest, "--no-config", "--no-log", *extra, code=status)
        assert json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == status
        warnings = (dest / "WARNINGS.md").read_text()
        if status:
            recovery[d.name] = status
            tag = "SKIP3" if status == 3 else "FAIL2"
            assert tag in log and tag in warnings
            for name in ("script-01a.txt", "script-01b.txt", "review.tsv", "renamed.psam"):
                assert not (dest / name).exists()
        else:
            assert (dest / "review.tsv").is_file() and warnings.strip()
        return dest

    def equal(name, r, java):
        left, right = (v.read_bytes().replace(b"\r\n", b"\n") for v in (r, java))
        assert left == right, (name, left[:120], right[:120])
        comparisons[name] = {"rows": len(left.splitlines()), "sha256_lf": digest(left)}

    def pairs(d, con, miss, visits, expected):
        shutil.copyfile(con, d / "tmp/adc_dup.con")
        shutil.copyfile(miss, d / "tmp/adc_dup.imiss")
        for v in ("uds.tsv", "mds.tsv"):
            if visits != d:
                shutil.copyfile(visits / v, d / v)
        run(d, args.rscript, "--vanilla", SCRIPTS[0])
        dest = native(d, "con", con, "--missing", miss, "--uds", d / "uds.tsv", "--mds", d / "mds.tsv")
        equal(d.name + "-01a", d / "tmp/adc_dup_remove.tmp", dest / "script-01a.txt")
        rows = table(dest / "review.tsv")
        assert len(rows) == 2 * expected
        assert [int(r["pair"]) for r in rows] == [i//2 + 1 for i in range(2 * expected)]
        assert sum(r["script_action"] == "REMOVE" for r in rows) == comparisons[d.name + "-01a"]["rows"]
        return rows

    d = case("example")
    rows = pairs(d, EX / "pairs.tsv", EX / "missing.tsv", EX, 5)
    assert float(rows[0]["pi_hat"]) == 0.9999
    assert [r["iid"] for r in rows if r["reason"] == "FIRST_WITHOUT_FORM"] == ["01_NACC3", "01_NACC6"]
    d = case("grid")
    count = grid(d)
    rows = pairs(d, d / "pairs.tsv", d / "missing.tsv", d, count)
    assert count == 720 and comparisons["grid-01a"]["rows"] == 1296
    meta["grid_pairs"] = count
    for extra in (False, True):
        d = case("collision" if extra else "unique")
        names, report = screen(args, d, extra)
        pairs(d, d / "adc_dup.con", d / "adc_dup.imiss", EX, 4)
        post, expected = after01a(args, d, names, extra)
        run(d, args.rscript, "--vanilla", SCRIPTS[1])
        dest = native(d, "psam", post)
        assert len(table(dest / "review.tsv")) == len(expected)
        report.update(check_branch(args, d, expected, extra))
        if extra:
            equal("collision-01b", d / "tmp/adc_dup_naccid.tmp", dest / "script-01b.txt")
            assert not (dest / "renamed.psam").exists()
        else:
            equal("unique-01c", d / "tmp/adc_no_naccid_dups.psam", dest / "renamed.psam")
            assert not (dest / "script-01b.txt").exists()
        cases[d.name] = report

    for name in ("post", "duplicates", "blank", "prefix"):
        d = case(name)
        post = d / "tmp/adc_no_dup.psam"
        if name == "blank":
            post.write_bytes(b"#IID SEX\n01_NACC1 2\n02_NACC1 NA\n03_NACC1 1\n")
        elif name == "prefix":
            post.write_bytes(b"#IID SEX\nID12_NACC1 1\nID43_NACC1_dup 2\n21_NACC1_dup 1\n")
        else:
            shutil.copyfile(EX / (name + ".psam"), post)
        run(d, args.rscript, "--vanilla", SCRIPTS[1])
        dest = native(d, "psam", post)
        if name == "post":
            shutil.copyfile(post, d / "tmp/adc_no_naccid_dups.psam")
            run(d, args.rscript, "--vanilla", SCRIPTS[2])
            equal(name + "-01c", d / "tmp/adc_no_naccid_dups.psam", dest / "renamed.psam")
        else:
            equal(name + "-01b", d / "tmp/adc_dup_naccid.tmp", dest / "script-01b.txt")
            assert not (dest / "renamed.psam").exists() and "--remove" in (dest / "WARNINGS.md").read_text()

    for name, status in [("missing-table", 3), ("overlap", 2), ("incomplete", 2), ("invalid-fid", 2)]:
        d = case(name)
        uds = (EX / "uds.tsv").read_text()
        con = (EX / "pairs.tsv").read_text()
        if name == "overlap":
            uds += uds.splitlines()[2] + "\n"
        if name == "incomplete":
            uds = uds.replace("NACC3", "NACC33")
        if name == "invalid-fid":
            con = con.replace("\n0\t", "\nX\t")
        (d / "pairs.tsv").write_bytes(con.encode())
        if name != "missing-table":
            (d / "uds.tsv").write_bytes(uds.encode())
        native(d, "con", d / "pairs.tsv", "--missing", EX / "missing.tsv", "--uds", d / "uds.tsv",
               "--mds", EX / "mds.tsv", status=status)
    d = case("missing-key")
    for filename in ("pairs.tsv", "missing.tsv", "uds.tsv"):
        (d / filename).write_bytes((EX / filename).read_bytes().replace(b"NACC3", b"999"))
    native(d, "con", d / "pairs.tsv", "--missing", d / "missing.tsv", "--uds", d / "uds.tsv",
           "--mds", EX / "mds.tsv", status=2)
    assert "NACCID is an 01a missing code" in (d / "con/WARNINGS.md").read_text()
    native(case("missing-psam"), "psam", root / "absent.psam", status=3)
    native(case("wrong-mode"), "psam", EX / "post.psam", "--uds", EX / "uds.tsv", status=2)
    meta.update(cases=cases, comparisons=comparisons, recovery=recovery, jar_sha256=sha(args.jar))
    (root / "checked.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf8")
    print("Matched", len(comparisons), "original outputs and", count, "factorial pairs.",
          len(recovery), "recovery checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "java", "rscript", "archive", "plink", "plink2", "king", "out"):
        parser.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=True)
    compare(parser.parse_args())
