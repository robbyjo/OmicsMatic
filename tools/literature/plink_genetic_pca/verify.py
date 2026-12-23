#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify native hard-call genetic PCA against both PLINK engines and NumPy."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
from compare import compare
from panel import prepare, sha, ROOT

EXAMPLES = ROOT / "examples/plink-tools/pca"
STORED = ROOT / "src/test/resources/org/jlinalg/cli/plink-pca-reports"


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def maximum(a, b, tolerance=1e-9):
    assert a.shape == b.shape
    error = float(np.max(np.abs(a - b)))
    assert error <= tolerance, (error, tolerance)
    return error


def numpy_check(settings, target, result):
    """Decode original packed BED independently of the project reader and PLINK exports."""
    prefix = str(settings["bfile"])
    ids = [tuple(l.split()[:2]) for l in Path(prefix + ".fam").read_text().splitlines()]
    roles = {(r["fid"], r["iid"]):r for r in table(Path(settings["samples"]))}
    fitted = [i for i,pair in enumerate(ids) if roles[pair]["fit"] == "yes"]
    reference = [i for i,pair in enumerate(ids) if roles[pair]["frequency_reference"] == "yes"]
    selection = set(Path(settings["variants"]).read_text().splitlines())
    markers = [l.split() for l in Path(prefix + ".bim").read_text().splitlines()]
    chosen = [i for i,m in enumerate(markers) if m[1] in selection]
    assert len(chosen) == len(selection)
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8)
    assert raw[:3].tolist() == [108,27,1]
    pairs = np.unpackbits(raw[3:].reshape(len(markers),-1), axis=1, bitorder="little")[:, :2*len(ids)]
    codes = pairs[:,::2] + 2*pairs[:,1::2]
    dosages = np.array([2.,np.nan,1.,0.])[codes[chosen]]
    frequency = np.nanmean(dosages[:,reference], axis=1)/2
    assert np.all((frequency > 0) & (frequency < 1))
    weights = table(result / "projection-weights.tsv")
    assert [r["variant"] for r in weights] == [markers[i][1] for i in chosen]
    maximum(frequency, np.array([float(r["frequency"]) for r in weights]), 1e-15)
    scaled = (dosages - 2*frequency[:,None]) / np.sqrt(2*frequency*(1-frequency))[:,None]
    present = np.isfinite(scaled[:,fitted]).astype(float)
    z = np.nan_to_num(scaled)
    denominator = (present.T @ present if settings["pca-missing"] == "pairwise" else len(chosen))
    grm = (z[:, fitted].T @ z[:, fitted]) / denominator
    values, vectors = np.linalg.eigh(grm)
    k = int(settings["components"])
    full = np.array([float(r["eigenvalue"]) for r in table(result / "spectrum.tsv")])
    spectral = maximum(values[::-1],full)
    coords = table(result / "eigenvectors.tsv")
    assert [(r["fid"],r["iid"]) for r in coords] == [ids[i] for i in fitted]

    def pcs(rows):
        return np.array([[float(r[f"PC{i+1}"]) for i in range(k)] for r in rows])

    fitted_vectors = vectors[:,::-1][:,:k]
    fitted_vectors = fitted_vectors * np.sign((pcs(coords)*fitted_vectors).sum(axis=0))
    vector_error = maximum(fitted_vectors,pcs(coords))
    coefficients = z[:,fitted] @ fitted_vectors / (len(chosen) * values[::-1][:k])
    coefficient_error = maximum(coefficients,pcs(weights))
    roster = [(r["fid"],r["iid"]) for r in table(target)]
    selected = [ids.index(r) for r in roster]
    assert not set(selected).intersection(fitted)
    projected = table(result / "projected.tsv")
    assert [(r["fid"],r["iid"]) for r in projected] == roster
    observed = np.isfinite(scaled[:,selected]).sum(axis=0)
    assert [int(r["observed_variants"]) for r in projected] == observed.tolist()
    assert [r["status"] for r in projected] == [
        "COMPLETE" if count == len(chosen) else "PARTIALLY_IMPUTED" for count in observed]
    target_error = maximum(z[:,selected].T @ coefficients,pcs(projected))
    return dict(max_spectrum_error=spectral, max_fitted_error=vector_error,
                max_coefficient_error=coefficient_error, max_projected_error=target_error,
                projected=len(roster), projected_fields=k*len(roster),
                negative_eigenvalues=int((values < -1e-10*values[-1]).sum()))


def launch(args, options, dest, code=0):
    cmd = [args.java,"-jar",args.jar,"plink-tools","--no-config","--no-log"]
    for key, value in dict(options,out=dest).items():
        cmd += ["--"+key, str(value)]
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, timeout=300)
    if proc.returncode != code:
        raise ValueError((dest.name, proc.returncode, proc.stderr[-900:]))
    if code:
        label = b"FAIL2" if code == 2 else b"SKIP3"
        assert label in proc.stderr and label in (dest/"WARNINGS.md").read_bytes()
        assert json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == code
        assert not list(dest.glob("*.tsv"))
    assert not (dest/"admission").exists()


def historical(path, case, profile):
    suffixes = ["eigenval","eigenvec","eigenvec.var" if profile == "plink1" else "eigenvec.allele"]
    checked = {}
    for suffix in suffixes:
        saved = STORED / (case+"."+suffix)
        generated = path / "upstream" / ("pca."+suffix)
        expected = saved.read_bytes().replace(b"\r\n",b"\n")
        actual = generated.read_bytes().replace(b"\r\n",b"\n")
        if suffix.startswith("eigenvec."):
            # The adapter replaces IDs during staging. The archived reports use original BIM IDs.
            ledger = table(path/"variant-reference.tsv")
            mapping = {r["upstream_variant"]:r["variant"] for r in ledger}
            assert len(mapping) == len(set(mapping.values())) == len(ledger)
            lines = actual.decode().splitlines(keepends=True)
            for i in range(1,len(lines)):
                row = lines[i].split("\t")
                row[1] = mapping[row[1]]
                lines[i] = "\t".join(row)
            actual = "".join(lines).encode()
        assert actual == expected, (case,suffix)
        checked[suffix] = hashlib.sha256(expected).hexdigest()
    return checked


def verify(args):
    args.out.mkdir(parents=True, exist_ok=False)
    jar = sha(args.jar)
    bench = args.out / "panel"
    panel = prepare(args.inputs,bench)
    synthetic = args.out / "targets.tsv"
    synthetic.write_bytes(b"fid\tiid\nF11\tI129\nF1\tI1\nF2\tI2\n")
    tests = {}
    for case in sorted(EXAMPLES.glob("plink*-pca-*.json")):
        settings = json.loads(case.read_bytes())
        assert settings["algorithm"] == "exact"
        for key in ("samples","bfile","variants"):
            settings[key] = ROOT / settings[key]
        tests[case.stem] = (settings,synthetic)
        if "-all-" in case.stem:
            study = dict(settings, bfile=bench/"panel", samples=bench/"samples.tsv",
                         variants=bench/"variants.txt", components="10")
            study["genome-build"] = "GRCh37"
            study["missing-genotypes"] = "error"
            tests["chr1-"+settings["engine"]+"-"+settings["pca-missing"]] = (study,bench/"targets.tsv")
    comparisons = {}
    for case, (settings, target) in tests.items():
        profile = settings["engine"]
        original = args.out / (case+"-original")
        native = args.out / (case+"-java")
        launch(args,dict(settings,home=args.home),original)
        options = dict(settings,engine="native")
        del options["home"]
        options.update({"pca-weights":profile,"project-samples":target})
        if options["missing-genotypes"] == "upstream":
            options["missing-genotypes"] = "allow"
        launch(args,options,native)
        record = compare(native,original,profile)
        record["independent"] = numpy_check(settings,target,native)
        if target == synthetic:
            record["archived"] = historical(original,case,profile)
        comparisons[case] = record
        print(case,record["numeric_fields"],record["independent"]["max_projected_error"],flush=True)
    assert len(comparisons) == 9
    settings = dict(tests["plink2-pca-all-mean"][0],engine="native")
    del settings["home"]
    settings.update({"pca-weights":"plink2","missing-genotypes":"allow"})
    bad = args.out/"bad-targets.tsv"
    bad.write_bytes(b"fid\tiid\nF3\tI3\n")
    tests = {
        "unavailable": ({"bfile":args.out/"absent"},3),
        "missing-roster": ({"project-samples":args.out/"absent.tsv"},3),
        "target-in-fit": ({"project-samples":bad},2),
        "no-missing": ({"missing-genotypes":"error"},2),
        "randomized": ({"algorithm":"approx","seed":"17"},2),
        "wrong-profile": ({"pca-weights":"plink1"},2),
        "budget": ({"maximum-quality-products":"12"},2),
        "residual": ({"maximum-relative-eigen-residual":"1e-30"},2),
    }
    for name,(edits,code) in tests.items():
        launch(args,dict(settings,**edits),args.out/name,code)
    assert sha(args.jar) == jar
    return dict(jar_sha256=jar, panel=panel, comparisons=comparisons,
                recovery={k:t[1] for k,t in tests.items()},
                numeric_fields=sum(x["numeric_fields"] for x in comparisons.values()),
                projected_fields=sum(x["independent"]["projected_fields"] for x in comparisons.values()),
                numpy=np.__version__)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions. Omit Python -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs","jar","home","out"):
        parser.add_argument("--"+name,type=lambda s:Path(s).resolve(),required=True)
    parser.add_argument("--java",default="java")
    options = parser.parse_args()
    report = verify(options)
    (options.out/"checked.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
