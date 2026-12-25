# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise three routes to LTPI covariance, checking the paper algebra and archived LTPI routine."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import os, json
from pathlib import Path
import subprocess
import sys
import zipfile

import numpy as np
import openpyxl
import pandas as pd

from batch import generate

PINS = {
    "P147.xlsx": "e420656d092e28024e53e68973a5655a3e7ba4c72d38878e46eeb00f66724003",
    "P035.xlsx": "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765",
    "LTPI-main.zip": "8f9c76dcf068aa0490eb97e262a2d50c46dabb876a54d1907ced3e41d50d43cc",
}
# GLGC original LDSC run. Both h2 estimates are from the same bivariate fit.
HDL_TG = (0.23599320757000983, 0.26883331520002024, -0.6062355385559722,
          -0.2806445643457307, -0.15269776740779356)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def write(f, header, rows):
    with f.open("x", encoding="utf-8", newline="") as stream:
        t = csv.writer(stream, delimiter="\t", lineterminator="\n")
        t.writerow(header.split() if isinstance(header, str) else header)
        t.writerows(rows)


def read(f):
    with f.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def frame(f):
    return pd.read_csv(f, sep="\t", float_precision="round_trip")


def invoke(args, operation, *flags, code=0):
    dest = Path(flags[-1])
    result = subprocess.run([args.java, "-jar", args.jar, "ltpi", operation, *flags],
                            cwd=args.out)
    check(result.returncode == code, f"{operation} returned {result.returncode} at {dest.name}")
    check(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code, "Status mismatch")


def matrix(path, names, values, order):
    write(path, ["id", *[names[i] for i in order]],
          ([names[i], *[values[i, j] for j in order]] for i in order))


def run(args, key, data, target, source, *, joint=None, intercepts=None, native=None):
    """Use R's original input order and reorder only when comparing the Java outputs."""
    d = args.out/key
    d.mkdir()
    names, h, scales, pairs = data
    write(d/"h2.tsv", "trait h2 scale", zip(names, h, scales))
    write(d/"pairs.tsv", "trait1 trait2 rg gcov_intercept", pairs)
    subprocess.run([args.rscript, "--vanilla", Path(__file__).with_name("reference.R"), d], env=dict(os.environ, LC_ALL="C"), check=True)
    params = ["--h2", d/"h2.tsv"]
    if joint is not None:
        matrix(d/"S.tsv", names, joint, list(range(len(h))))
        matrix(d/"I.tsv", names, intercepts, list(reversed(range(len(h)))))
        params = ["--s", d/"S.tsv", "--i", d/"I.tsv"]
    elif native:
        params = ["--h2", native/"h2"/"estimates.tsv", "--rg-dir", native/"rg"]
    elif key == "GLGC":
        (d/"stock.txt").write_text("p1 p2 rg h2_obs h2_int gcov_int\n"
                                    f"HDL TG {pairs[0][2]} {h[1]} 0.7572094480457201 {pairs[0][3]}\n")
        params += ["--pairs", d/"stock.txt"]
    else:
        params += ["--pairs", d/"pairs.tsv"]
    out = d/"fit"
    invoke(args, "covariance", *params, "--pi", target, "--out", out)
    order = [target] + [k for k in names if k != target]
    idx = [names.index(k) for k in order]
    errors, matrices, minima = {}, {}, {}
    spectrum = {r["matrix"]: r for r in read(out/"spectrum.tsv")}
    for stem in ("gencov", "envcov", "total"):
        expected = frame(d/(stem+".reference.tsv"))
        observed = frame(out/(stem+".tsv"))
        check(expected.columns.tolist() == names and observed.columns.tolist() == order, stem+" trait labels")
        m = observed.to_numpy()
        check(np.array_equal(m, m.T), stem+" symmetry")
        matrices[stem] = m
        errors[stem] = float(np.max(np.abs(m - expected.to_numpy()[np.ix_(idx, idx)])))
        check(errors[stem] < 2e-13, stem+" reference")
        ev = np.linalg.eigvalsh(m)
        minima[stem] = float(ev[0])
        check(abs(float(spectrum[stem]["min_eigenvalue"])-ev[0]) < 1e-11 and
              abs(float(spectrum[stem]["max_eigenvalue"])-ev[-1]) < 1e-11, stem+" eigenvalues")
        if ev[0] < -1e-10:
            check(spectrum[stem]["status"] == "indefinite" and
                  "indefinite" in (out/"WARNINGS.md").read_text(encoding="utf-8"), stem+" warning")
    check(np.all(np.diag(matrices["total"]) == 1), "Unit diagonal")
    if joint is not None:
        check(np.array_equal(matrices["gencov"], joint[np.ix_(idx,idx)]), "Preserve S")
    # LTPI v1.0 expects a normalized environmental correlation in this helper.
    ce = pd.DataFrame(np.eye(len(h)), columns=names, index=names)
    for a, b, _, value in pairs:
        ce.loc[a, b] = ce.loc[b, a] = value
    ce = ce.loc[order, order]
    upstream = source.envcov_QC(ce, pd.DataFrame(matrices["gencov"], index=order, columns=order))
    upstream_error = float(np.max(np.abs(upstream.to_numpy()-matrices["envcov"])))
    check(upstream_error < 2e-13, "LTPI v1.0 environmental scaling")
    ledger = read(out/"pairs.tsv")
    check(len(ledger) == len(pairs) and len(read(out/"traits.tsv")) == len(h), "Ledger dimensions")
    for row, (i, j) in zip(ledger, itertools.combinations(range(len(h)), 2)):
        check([row["trait1"], row["trait2"]] == [order[i], order[j]], "Pair alignment")
        check(float(row["gcov_intercept"]) == ce.iloc[i, j], "Fitted intercept")
        for k, label in [("genetic","gencov"),("environmental","envcov"),("total","total")]:
            check(float(row[k]) == matrices[label][i, j], "Pair value")
    report = dict(traits=len(h), pairs=len(pairs), target=target, r_errors=errors,
                  ltpi_error=upstream_error, minima=minima,
                  files={file.name: digest(file) for file in sorted(out.glob("*.tsv"))})
    print(key, report["traits"], report["pairs"], minima, flush=True)
    return report


def from_cov(names, s, intercepts):
    h = np.diag(s)
    pairs = [(names[i], names[j], s[i, j]/np.sqrt(h[i]*h[j]), intercepts[i, j])
             for i, j in itertools.combinations(range(len(names)), 2)]
    return names, h, ["liability"]*len(names), pairs


def p035(args, source, results):
    book = openpyxl.load_workbook(args.inputs/"P035.xlsx", read_only=True, data_only=True)
    sheet = book["Suppl. Table 1"]
    rows = list(sheet.iter_rows(min_row=3, max_row=49, max_col=15, values_only=True))
    book.close()
    labels = "AN OCD TS SCZ BIP ASD ADHD PTSD MD ANX CUD AUD NIC OUD".split()
    for pos in (0, 16, 32):
        check(list(rows[pos][1:]) == labels == [r[0] for r in rows[pos+1:pos+15]], "P035 axes")
    def read_matrix(pos):
        m = np.array([[float(str(v).split()[0]) if not str(v).startswith("<") else np.nan
                       for v in r[1:]] for r in rows[pos+1:pos+15]])
        check(np.array_equal(m, m.T, equal_nan=True), "P035 matrix")
        return m
    s, rg, intercepts = map(read_matrix, [0, 16, 32])
    check(np.isnan(s).sum() == 2 and np.isnan(s[5,11]), "Expected ASD–AUD bound")
    pairs = [(labels[i], labels[j], rg[i,j], intercepts[i,j])
             for i,j in itertools.combinations(range(14), 2)]
    panel = (labels, np.diag(s), ["liability"]*14, pairs)
    results["P035_rg"] = run(args, "P035_rg", panel, "SCZ", source)
    # Preserve the bound. Use each of the two complete 13-trait submatrices separately.
    for omit in ["AUD","ASD"]:
        ids = [i for i, name in enumerate(labels) if name != omit]
        sub, inter = (m[np.ix_(ids,ids)] for m in (s,intercepts))
        key = "P035_without_"+omit
        panel = from_cov([labels[i] for i in ids], sub, inter)
        results[key] = run(args, key, panel, "SCZ", source, joint=sub, intercepts=inter)


def p147(args, source, results):
    book = openpyxl.load_workbook(args.inputs/"P147.xlsx", read_only=True, data_only=True)
    rows = list(book["Supplementary Data Table1"].values)
    book.close()
    check(rows[0][0] == "PheCode" and rows[0][5] == "H2", "P147 headers")
    traits = [str(r[0]) for r in rows[1:]]
    h = [r[5] for r in rows[1:]]
    check(len(set(traits)) == 63 and traits[0] == "585.3", "P147 manual panel")
    # The source workbook does not give the pair estimates. Test a declared
    # synthetic structure, never fill missing study estimates implicitly.
    pairs = [(p,q,0.125,-0.005) for p,q in itertools.combinations(traits,2)]
    data = traits, h, ["liability"]*63, pairs
    key = "P147_synthetic_pairs"
    results[key] = run(args, key, data, traits[0], source)
    d = args.out/key
    write(d/"unavailable.tsv", "trait1 trait2 rg gcov_intercept", [])
    invoke(args, "covariance", "--pi", traits[0], "--h2", d/"h2.tsv", "--pairs",
           d/"unavailable.tsv", "--out", d/"unavailable", code=2)
    check(not list((d/"unavailable").glob("*.tsv")), "Published incomplete matrices")


def original(args, source, results):
    with zipfile.ZipFile(args.inputs/"LTPI-main.zip") as archive:
        for label in ("bin","con"):
            frame_in = pd.read_csv(io.BytesIO(archive.read(
                f"LTPI-main/example/genetic_covariance_{label}.txt")), sep="\t")
            names = frame_in.columns.tolist()
            s = frame_in.to_numpy()
            inter = np.array([[1.08,.12,-.1],[.12,.94,-.25],[-.1,-.25,1.02]])
            key = "LTPI_"+label+"_synthetic_intercepts"
            data = from_cov(names, s, inter)
            if label == "con":
                data[2][1:] = ["observed","observed"]
            results[key] = run(args, key, data, names[0], source, joint=s, intercepts=inter)
            folder = args.out/key
            fit = folder/"fit"
            if label == "bin":
                invoke(args, "select", "--gencov", fit/"gencov.tsv", "--pi", names[0], "--Q", "3",
                       "--out", folder/"selection")
                selection = read(folder/"selection"/"r2_summary.tsv")
                check(len(selection) == 2 and selection[0]["TID"] == "trait_B", "LTPI trait selection")
                results[key]["selected"] = [r["TID"] for r in selection]
            else:
                write(folder/"bin.config_summary", "CONF EG G_SE", [["01",0.2,0.5]])
                with gzip.open(folder/"bin.ltpi_scores.gz","wt",encoding="utf8") as stream:
                    stream.write("IID LTPI CONF\nA 0.2 01\nB 0.2 01\n")
                write(folder/"x.tsv", ["IID",names[2],names[1]], [["A",0.7,-0.2],["B",0.4,"NA"]])
                invoke(args, "quantitative", "--gencov", fit/"gencov.tsv", "--envcov", fit/"envcov.tsv",
                       "--con", folder/"x.tsv", "--bout", folder/"bin", "--out", folder/"scores")
                scored = read(folder/"scores"/"ltpi_scores.tsv")
                e = pd.read_csv(folder/"envcov.reference.tsv",sep="\t").to_numpy()
                test = (s+e)[1:,1:]
                contrast = np.linalg.solve(test, s[0,1:])
                expected = 0.2+0.5/np.sqrt(s[0,0])*np.array([[-0.2,0.7]@contrast, 0.4*s[0,2]/test[1,1]])
                check([r["IID"] for r in scored] == ["A","B"], "LTPI row order")
                error = float(max(abs(expected-np.array([float(r["LTPI"]) for r in scored]))))
                check(error < 1e-12, "Downstream conditional scores")
                results[key]["score_error"] = error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ["java","jar","rscript","inputs","out"]:
        parser.add_argument("--"+field, type=Path, required=True)
    args = parser.parse_args()
    for key,path in vars(args).items():
        setattr(args,key,path.resolve())
    for name, pin in PINS.items():
        check(digest(args.inputs/name) == pin, "Unexpected source bytes "+name)
    args.out.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(args.inputs/"LTPI-main.zip"/"LTPI-main"/"framework"))
    import ltpi_utils as ltpi
    check("LTPI-main.zip" in ltpi.__file__, "Check the LTPI release path")
    results = {}
    a,b,rg,ce,cov = HDL_TG
    data = ["HDL","TG"], [a,b], ["observed"]*2, [("HDL","TG",rg,ce)]
    results["GLGC"] = run(args,"GLGC",data,"TG",ltpi)
    check(abs(frame(args.out/"GLGC/fit/gencov.tsv").iat[0,1]-cov) < 1e-14, "Original GLGC covariance")
    p035(args,ltpi,results)
    p147(args,ltpi,results)
    original(args,ltpi,results)
    native = args.out/"generated"
    generate(args.java,args.jar,native)
    h2 = read(native/"h2/estimates.tsv")
    ds = read(native/"rg/diagnostics.tsv")
    data = ([r["trait"] for r in h2], [float(r["h2"]) for r in h2], [r["scale"] for r in h2],
            [(r["trait1"],r["trait2"],float(r["raw_rg"]),float(r["gcov_intercept"])) for r in ds])
    results["native_batch"] = run(args,"native_batch",data,"B",ltpi,native=native)
    for name, pin in PINS.items():
        check(digest(args.inputs/name) == pin, "Changed input "+name)
    (args.out/"comparison.json").write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    print("PASS", len(results), "panels", sum(3*r["traits"]**2 for r in results.values()), "matrix entries")


if __name__ == "__main__":
    main()
