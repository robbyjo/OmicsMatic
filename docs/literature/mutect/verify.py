"""Numerical comparison for R006. Uses only published aggregate data and synthetic counts."""
import argparse
import csv
from decimal import Decimal as D, localcontext
from hashlib import sha256
import io
import json
from pathlib import Path
import random
import subprocess
import tempfile
import urllib.request
import warnings

import numpy as np
import openpyxl
from scipy.stats import binom

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
PINS = {
    "original.xlsx": ("PMC3833702.1/NIHMS438372-supplement-1.xlsx",
                      "da3ab7c0ac3d6a547d9d6156d398220d92484af8fc78498f0bb098f61f631d38"),
    "method.xml": ("PMC3833702.1/PMC3833702.1.xml",
                   "b6e2a1ff3820432f9cb7ebab4b200300e803136596130ed6d075ffc10bcaad19"),
    "methods.pdf": ("PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf",
                    "5e5061f050a00f2f36307762670f740b504f9a742dde6d7f5e4b3f8f9a58ef56"),
}


def source(opts, name):
    path = opts.source / name
    suffix, expected = PINS[name]
    if path.is_file():
        data = path.read_bytes()
    else:
        with urllib.request.urlopen(BASE + suffix, timeout=60) as reply:
            data = reply.read(2_000_000)
    assert sha256(data).hexdigest() == expected, name
    return data


def invoke(opts, folder, label, operation, header, records, expected=0):
    path = folder / (label + ".tsv")
    dest = folder / label
    if records is not None:
        with path.open("w", newline="", encoding="utf-8") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(header.split())
            writer.writerows(records)
    cmd = [opts.java, "-jar", opts.jar.resolve(), "mutect", operation,
           "--input", path, "--out", dest, "--no-config", "--no-log"]
    result = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=90)
    assert result.returncode == expected, (label, result.returncode, result.stderr[:180])
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == expected
    output = dest / (operation + ".tsv")
    if expected:
        assert not output.exists() and not (dest / "summary.tsv").exists()
        status = "SKIP3" if expected == 3 else "FAIL2"
        assert status in (dest / "WARNINGS.md").read_text()
        return None
    with output.open(encoding="utf-8") as inp:
        rows = list(csv.DictReader(inp, delimiter="\t"))
    assert len(rows) == len(records)
    return rows


def matrix(opts, folder):
    # Use only the aggregate numerical sheet of the original publication.
    book = openpyxl.load_workbook(io.BytesIO(source(opts, "original.xlsx")), read_only=True, data_only=True)
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Unknown extension is not supported")
            table = list(book["SuppT1 - Sensitivity Matrix"].values)
    finally:
        book.close()
    grid = [(row[1], table[1][j], row[j]) for row in table[2:52] for j in range(2,16)]
    assert len(grid) == 700
    actual = invoke(opts, folder, "matrix", "benchmark", "depth fraction reported", grid)
    uniform, worst, independent = [], [], []
    for (n, f, published), row in zip(grid, actual):
        assert int(row["depth"]) == n and float(row["fraction"]) == f and float(row["reported"]) == published
        a, b = float(row["uniform"]), float(row["worst_case"])
        uniform.append(abs(a-published))
        worst.append(abs(b-published))
        # Invert a separate SciPy binomial tail to test the second calculation against the
        # first without using any internal threshold or discrete cutoff emitted by Java.
        e = 10**(-3.5)
        if 1e-8 < published < 1-1e-8:
            p = f*(1-e)+(1-f)*e/3
            k = np.argmin(np.abs(binom.sf(np.arange(n),n,p)-published))
            independent.append(abs(float(binom.sf(k,n,f*(1-e)+(1-f)*e))-b))
    assert max(uniform) < 1e-11
    assert sum(d < 1e-11 for d in worst) == 355
    assert abs(max(worst)-0.018033385864649643) < 1e-11
    assert len(independent) > 200 and max(independent) < 1e-11
    return dict(cells=len(uniform), uniform_max_error=max(uniform),
                worst_case_matches=sum(d < 1e-11 for d in worst),
                worst_case_max_difference=max(worst), independent_cells=len(independent),
                independent_max_error=max(independent))


COLUMNS = ("id quality ref_plus ref_minus alt_plus alt_minus other_plus other_minus "
           "amplicons below15 nonsynonymous in_1000g common_dbsnp142 low_quality_region "
           "universal_with_controls noisy_sample gnomad_excluded visual_excluded")


def panel(opts, folder):
    rng = random.Random(6006)
    records, expected = [], []
    for i in range(240):
        q = rng.sample(range(5,61), 1+i%5)
        groups = []
        for _ in q:
            groups.append((rng.randint(5,60), rng.randint(1,50), rng.randint(0,5),
                           0 if i%8 == 0 else rng.randint(0,6), rng.randint(0,2), rng.randint(0,2)))
        vectors = list(zip(*groups))
        depth = sum(sum(bin_counts) for bin_counts in groups)
        count = sum(sum(v) for v in vectors[2:4])
        f = D(count)/depth
        # Direct multiplication of Decimal probabilities under each model.
        null, alternative = D(1), D(1)
        for quality, (a,b,c,d,u,v) in zip(q,groups):
            e = D(10)**(-D(quality)/10)
            null *= (1-e)**(a+b) * (e/3)**(c+d+u+v)
            alternative *= ((1-f)*(1-e)+f*e/3)**(a+b) * (f*(1-e)+(1-f)*e/3)**(c+d) * (e/3)**(u+v)
        expected_lod = float((alternative/null).log10())
        flags = [1,0,0,0,0,0,0,0]
        if i%5 == 0:
            ix = i//5%8
            flags[ix] = 1-flags[ix]
        if i%7 == 0:
            flags[7] = "NA"
        state = "retained_for_review"
        if "NA" in flags:
            state = "incomplete"
        if (depth < 15 or f < D(".02") or (count and not all(sum(v) > 0 for v in vectors[2:4]))
                or flags[0] == 0 or 1 in flags[1:]):
            state = "excluded"
        low = 17 if i%9 == 0 else 16
        if low == 17:
            state = "gene_not_evaluable"
        expected.append((depth, count, float(f), expected_lod, state))
        records.append([str(i)] + [",".join(map(str,col)) for col in [q,*vectors]] + [20,low,*flags])
    results = invoke(opts,folder,"panel","panel",COLUMNS,records)
    error = []
    for i, ((n, count, f, lod, state), row) in enumerate(zip(expected,results)):
        assert int(row["id"]) == i and int(row["depth"]) == n and int(row["support"]) == count
        assert abs(float(row["fraction"])-f) < 1e-15 and row["review"] == state
        error.append(abs(float(row["tumor_lod"])-lod))
    assert max(error) < 2e-12
    invoke(opts,folder,"duplicate","panel",COLUMNS,[records[0],records[0]],2)
    invoke(opts,folder,"missing","panel",COLUMNS,None,3)
    return dict(rows=len(error), maximum_lod_difference=max(error),
                outcomes={s:sum(r["review"]==s for r in results) for s in sorted({r["review"] for r in results})})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    opts = parser.parse_args()
    source(opts,"method.xml")
    source(opts,"methods.pdf")
    with tempfile.TemporaryDirectory() as d, localcontext() as context:
        context.prec = 60
        report = dict(jar_sha256=sha256(opts.jar.read_bytes()).hexdigest(),
                      source_sha256={name:item[1] for name,item in PINS.items()},
                      matrix=matrix(opts,Path(d)), panel=panel(opts,Path(d)), missing=3, duplicate=2,
                      scope="Method paper sensitivity matrix and synthetic numerical panel checks. No original R006 measurements.")
    with opts.out.open("x",encoding="utf-8") as out:
        json.dump(report,out,indent=2)
        out.write("\n")
