"""Audit R018 Table 10 and compare unadjusted results with independent R runs.

Run with Python 3.11+ and provide the original public workbook, JAR and Rscript.
Supply a new scratch folder. The workbook is never modified.
"""

import argparse
import os
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import zipfile
import xml.etree.ElementTree as ET


def rows(p):
    with p.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(p):
    with Path(p).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def xlsx(path):
    z = zipfile.ZipFile(path)
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"

    def txt(e):
        return "".join(t.text or "" for t in e.iter(ns + "t"))

    strings = (
        [txt(e) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        if "xl/sharedStrings.xml" in z.namelist()
        else []
    )
    sheets = [
        v.attrib["name"]
        for v in ET.fromstring(z.read("xl/workbook.xml")).iter(ns + "sheet")
    ]

    def sheet(n):
        for row in ET.fromstring(z.read("xl/worksheets/sheet%d.xml" % n)).iter(
            ns + "row"
        ):
            record = {}
            for c in row.iter(ns + "c"):
                a = c.attrib
                val = c.findtext(ns + "v")
                key = re.sub(r"[0-9]+", "", a["r"])
                record[key] = (
                    strings[int(val)]
                    if a.get("t") == "s"
                    else txt(c)
                    if a.get("t") == "inlineStr"
                    else val
                )
            yield record

    result = list(sheet(10))
    z.close()
    return sheets, result


def verify_table(folder, path, run):
    assert (
        sha(path) == "3a42096a2324bdcce239e3d8bb5b2a9e6f1134b2e36e3000d8f136035069ba19"
    )
    sheets, table = xlsx(path)
    assert sheets[9] == "Metastatic tropism" and len(table) == 385
    target = {}
    intervals = []
    blank = 0
    zero = 0
    with (folder / "adjust.tsv").open("w", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(["tumor", "gene", "site", "group", "p"])
        for row in table[1:]:
            for b, p, l, h, q in zip(
                "DEF", "KLM", "RST", ("Y", "Z", "AA"), ("AF", "AG", "AH")
            ):
                if row[p] is None:
                    assert row[q] is None
                    blank += 1
                    continue
                key = (row["B"], row["A"], row["C"], table[0][p].split(".", 1)[1])
                assert key not in target
                target[key] = float(row[q])
                w.writerow([*key, row[p]])
                zero += float(row[p]) == 0
                try:
                    beta, lo, hi = [math.log(float(row[c])) for c in (b, l, h)]
                    if all(map(math.isfinite, [beta, lo, hi])) and hi > lo:
                        intervals.append(
                            (
                                abs(beta - (hi + lo) / 2),
                                abs(
                                    math.erfc(
                                        abs(beta)
                                        * 1.959963984540054
                                        * math.sqrt(2)
                                        / (hi - lo)
                                    )
                                    - float(row[p])
                                ),
                            )
                        )
                except (TypeError, ValueError):
                    pass
    result = dict(
        genes_and_hotspots=len({row["A"] for row in table[1:]}),
        tumor_types=len({row["B"] for row in table[1:]}),
        rows=len(table) - 1,
        missing=blank,
        zeros=zero,
        pairs=len(target),
        workbook_sha256=sha(path),
        usable_intervals=len(intervals),
        centered_log_intervals=sum(a < 1e-8 for a, b in intervals),
        reconstructed_p_within_1e_6=sum(b < 1e-6 for a, b in intervals),
    )
    for family in ("sites", "genes"):
        out = run("multinom-adjust", "adjust.tsv", ["--across", family])
        t = rows(out / "results.tsv")
        errors = []
        got = set()
        for row in t:
            k = tuple(row[c] for c in ("tumor", "gene", "site", "group"))
            assert k not in got
            got.add(k)
            errors.append(abs(float(row["bh"]) - target[k]))
        assert got == set(target)
        result[family] = dict(
            max_error=max(errors), agree_1e_12=sum(e < 1e-12 for e in errors)
        )
    assert (
        result["sites"]["agree_1e_12"] == 1148 and result["genes"]["agree_1e_12"] == 323
    )
    return result


def verify(folder, exe, rs, java, workbook):
    if not __debug__:
        raise RuntimeError(
            "Run without Python optimization to keep all verification checks active"
        )
    proj = Path(__file__).resolve().with_name("check.R")
    cp = subprocess.run(
        [rs, "--vanilla", proj, folder],
        cwd=folder,
        env=os.environ,
        capture_output=True,
        timeout=150,
    )
    assert cp.returncode == 0, cp.stderr[-400:]

    def invoke(op, input, args):
        path = folder / (op + ("-" + args[-1] if op == "multinom-adjust" else ""))
        q = subprocess.run(
            [
                java,
                *exe,
                "study-stats",
                op,
                "--no-config",
                "--no-log",
                "--input",
                folder / input,
                "--out",
                path,
                *args,
            ],
            cwd=folder,
            env=os.environ,
            capture_output=True,
            timeout=300,
        )
        assert q.returncode == 0 and (path / "results.tsv").is_file(), (
            q.stdout[-280:],
            q.stderr[-590:],
        )
        return path

    a = invoke("multinom", "tropism.tsv", ["--adjust", "age,tmb,fga,male"])
    b = invoke(
        "mice",
        "nmr.tsv",
        [
            "--rscript",
            rs,
            "--imputations",
            "4",
            "--iterations",
            "6",
            "--donors",
            "4",
            "--seed",
            "765",
        ],
    )
    raw = rows(folder / "nnet.tsv")
    pred = {r["id"]: r for r in rows(folder / "fitted-ref.tsv")}
    fit = {(r["site"], r["term"]): r for r in rows(a / "results.tsv")}
    assert len(raw) == len(fit) == 14 and {r["reference"] for r in fit.values()} == {
        "Bone"
    }
    err = {
        f: max(abs(float(fit[r["site"], r["term"]][f]) - float(r[f])) for r in raw)
        for f in ("beta", "se", "p")
    }
    for k, v in [("low95", -1), ("high95", 1)]:
        err[k] = max(
            abs(
                float(fit[r["site"], r["term"]][k])
                / math.exp(float(r["beta"]) + v * 1.959963984540054 * float(r["se"]))
                - 1
            )
            for r in raw
        )
    actual = rows(a / "fitted.tsv")
    assert len(actual) == 1440
    err["fitted"] = max(
        abs(float(r["probability"]) - float(pred[r["id"]][r["site"]])) for r in actual
    )
    contrasts = {
        r["site"]: r
        for r in rows(a / "contrasts.tsv")
        if r["against"] == "High" and r["group"] == "Low"
    }
    assert len(contrasts) == 2
    err["pairwise"] = max(
        abs(float(contrasts[r["site"]][f]) - float(r[f]))
        for r in rows(folder / "contrast-ref.tsv")
        for f in ("beta", "se")
    )
    assert max(err.values()) < 1e-5
    original = rows(folder / "nmr.tsv")
    missing = observed = 0
    md = 0
    for i in range(1, 5):
        gold = rows(folder / f"ref-{i}.tsv")
        full = rows(b / f"complete-{i}.tsv")
        assert len(full) == len(gold) == 200
        for x, y, z in zip(original, full, gold):
            assert x["id"] == y["id"]
            for j, c in enumerate(("lipid", "glucose", "other", "age"), 1):
                md = max(md, abs(float(y[c]) - float(z["V" + str(j)])))
                if x[c] == "NA":
                    missing += 1
                else:
                    observed += 1
                    assert float(y[c]) == float(x[c])
    assert md < 1e-12 and missing > 0 and len(rows(b / "chains.tsv")) == 48
    result = dict(
        nnet_edition="7.3-20",
        mice_edition="3.20.0",
        source_sha256=sha(proj),
        nnet_max_error=err,
        interval_errors="relative",
        other_errors="absolute",
        coefficients=14,
        subjects=480,
        probabilities=1440,
        imputations=4,
        missing_cells_across_draws=missing,
        unchanged_cells_across_draws=observed,
        mice_max_abs_error=md,
        chains=48,
    )
    result["table10"] = verify_table(folder, workbook, invoke)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("rscript", "java", "jar", "workbook", "scratch"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=False)
    report = verify(
        args.scratch.resolve(),
        ["-jar", args.jar.resolve()],
        args.rscript.resolve(),
        args.java.resolve(),
        args.workbook.resolve(),
    )
    report["jar_sha256"] = sha(args.jar)
    print(json.dumps(report, indent=2))
