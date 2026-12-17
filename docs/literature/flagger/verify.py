"""Pinned Flagger v0.1 histogram comparison and P235 aggregate accounting."""
import argparse
import csv
import hashlib
import io
import json
import math
import runpy
import subprocess
import sys
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import openpyxl
from scipy.stats import norm, poisson


REV = "ab82fa88d58a7916ec1bea7193c2728c6bcc371b"
BASE = f"https://raw.githubusercontent.com/mobinasri/flagger/{REV}/programs/src/"
CORE = "coverage_frequency_distribution_extra_constrained_poisson.py"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/"
SOURCES = {
    "PMC11344006.1.xml": (PMC + "PMC11344006.1.xml", "98a4afb2d954b91d5b6a0a0669e41cf7ed882932726f1ae6bf0e339a3653b174"),
    CORE: (BASE + CORE, "a7ed38e96b992b4043c378b74e747d017353ba89a800628dc7102988a61f957f"),
    "fit_gmm.py": (BASE + "fit_gmm.py", "9a1b0e229a6862350cbf965c7b72eda51485607f140a1e789826ffd2c7050ce0"),
    "mmc2.xlsx": (PMC + "mmc2.xlsx", "e3a9d79048b01e3f5bc252115cec1c1d27d29323e602338891529dcc61ce5aee"),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def obtain(name, source):
    url, pin = SOURCES[name]
    local = source / name
    if local.exists():
        payload = local.read_bytes()
    else:
        with urllib.request.urlopen(url, timeout=75) as f:
            payload = f.read(5_000_001)
    if digest(payload) != pin:
        raise ValueError(f"Verify source and digest for {name}")
    return payload


def read(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def invoke(options, folder, sub, name, file, *flags, expected=0):
    dest = folder / name
    r = subprocess.run([options.java, "-jar", options.jar.resolve(), "flagger", sub, "--input", file,
                        *flags, "--out", dest, "--no-config", "--no-log"], cwd=folder, timeout=120,
                       capture_output=True)
    assert r.returncode == expected, (name, r.returncode, r.stderr[:400])
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == expected
    if expected:
        assert not (dest / "probabilities.tsv").exists()
        assert ("SKIP3" if expected == 3 else "FAIL2") in (dest / "WARNINGS.md").read_text()
        return None, dest
    return {r["metric"]: r["value"] for r in read(dest / "summary.tsv")}, dest


def histogram(mean, rate, weights, last):
    # For synthetic controls use non-Poisson variance in the normal mixture.
    frequencies = []
    for x in range(last+1):
        mass = weights[1]*poisson.pmf(x, rate)
        for k, w in enumerate(weights):
            if k == 1:
                continue
            multiple = .5 if k == 0 else k-1
            mass += w*norm.pdf(x, multiple*mean, math.sqrt(.8*mean*multiple))
        frequencies.append(round(100000*mass))
    return frequencies


def compare(options, folder, source_class, name, frequencies, start):
    path = folder / (name+".tsv")
    path.write_text("".join(f"{i}\t{n}\n" for i, n in enumerate(frequencies)))
    args = ["--start", str(start)] if start is not None else []
    summary, result = invoke(options, folder, "fit", name, path, *args)
    source = source_class.fit(dict(enumerate(frequencies)), tol=1e-4, max_iters=500,
                              start_point_cov_per_ploidy=start)
    mode = max(range(len(frequencies)), key=frequencies.__getitem__)
    scale = frequencies[mode] / source.pdf(mode)
    rows = read(result / "probabilities.tsv")
    assert len(rows) == len(frequencies)
    # Also exercise the unmodified launcher. Run only the two verified modules in the isolated folder.
    original = folder / (name+"-original.tsv")
    cmd = [sys.executable, "-I", "-B", "-c",
           "import runpy,sys; sys.path.insert(0, '.'); runpy.run_path('fit_gmm.py',run_name='__main__')",
           "--counts", str(path), "--output", str(original)]
    if start is not None:
        cmd += ["--cov", str(start)]
    subprocess.run(cmd, cwd=folder, timeout=120, capture_output=True, check=True)
    refrows = read(original)
    assert len(refrows) == len(rows)
    rounded = 0
    for i, r in enumerate(refrows):
        assert int(r["#coverage"]) == i and int(r["freq"]) == frequencies[i]
        for key in ("fit", "error", "duplicated", "haploid", "collapsed"):
            assert float(r[key]) == float(f"{float(rows[i][key]):.4f}"), (i, key)
            rounded += 1
    params = [float(summary[k]) for k in ("mean", "variance", "poisson_rate")]
    weights = [float(r["weight"]) for r in read(result / "components.tsv")]
    ref = [source.cov_per_ploidy, source.var_per_ploidy, source.err_rate,
           source.mixture_weight_extra, *source.mixture_weights]
    assert len(ref) == len(params)+len(weights)
    error = max(abs(a-b) for a, b in zip(ref, params+weights))
    assert error < 1e-10, (name, error)
    contrasts, scaled, independent = [], [], []
    for i, r in enumerate(rows):
        assert int(r["coverage"]) == i and int(r["frequency"]) == frequencies[i]
        scaled.append(abs(float(r["fit"]) - scale*source.pdf(i)))
        probs = [float(r[k]) for k in ("duplicated","error","haploid","collapsed")]
        historical = [source.probability_extra(i), source.probability_erroneous(i),
                      source.probability_haploid(i), source.probability_collapsed(i)]
        contrasts.extend(abs(a-b) for a,b in zip(probs, historical))
        # Recalculate the four posterior probabilities with independent component densities.
        values = []
        for k,w in enumerate(weights):
            f = .5 if k == 0 else k-1
            values.append(w*(poisson.pmf(i,params[2]) if k == 1 else
                             norm.pdf(i,params[0]*f,math.sqrt(params[1]*f))))
        total = math.fsum(values)
        assert total > 0
        alt = [v/total for v in values[:3]+[math.fsum(values[3:])]]
        independent.extend(abs(a-b) for a,b in zip(probs,alt))
    assert max(contrasts) < 1e-11 and max(scaled) < 1e-7 and max(independent) < 1e-12, name
    return dict(bins=len(rows), starting_mean=float(summary["initial_mean"]),
                iterations=int(summary["iterations"]), converged=summary["converged"],
                launcher_checks=rounded, parameter_checks=len(ref), probability_checks=len(contrasts), max_parameter_error=error,
                max_probability_error=max(contrasts), max_frequency_error=max(scaled),
                max_independent_error=max(independent))



def cohort(options, folder):
    xml = ET.fromstring(obtain("PMC11344006.1.xml",options.source))
    paragraphs = [" ".join("".join(node.itertext()).split()) for node in xml.findall(".//p")]
    text, = [p for p in paragraphs if "208 total human haplotypes" in p]
    assert "206 (99%)" in text and "one each" in text
    named = text.split("one each) from samples ")[1].split(" were fragmented")[0].split(" and ")
    assert named == ["HG01114", "HG02509"]
    wb = openpyxl.load_workbook(io.BytesIO(obtain("mmc2.xlsx",options.source)), read_only=True, data_only=True)
    people = {}
    try:
        for sheet in ("S1", "S2"):
            rows = list(wb[sheet].values)
            assert rows[4][:3] == ("Species","Cohort","Sample ID")
            for species, cohort_id, subject, *_ in rows[5:]:
                assert species == "human" and subject not in people
                people[subject] = cohort_id
    finally:
        wb.close()
    assert Counter(people.values()) == {"HPRC":29, "HPRC_PLUS":18, "HGSVC":57}
    # Use anonymous row keys for the Java test, preserving exact matches and absences.
    labels = {subject:f"row{n}" for n,subject in enumerate(people)}
    roster = folder / "people.tsv"
    roster.write_text("subject\tcohort\n" + "".join(f"{labels[k]}\t{v}\n" for k,v in people.items()))
    excl = folder / "reported.tsv"
    excl.write_text("subject\texcluded\n" + "".join(
        f"{labels.get(k,'absent'+str(n))}\t1\n" for n,k in enumerate(named)))
    q,dest = invoke(options,folder,"cohort","cohort-result",roster,"--excluded",excl)
    assert [int(q[k]) for k in ("people","observations","reported_exclusions","reported_remaining",
                                 "unmatched_exclusions")] == [104,208,2,206,1]
    assert abs(float(q["reported_fraction"]) - 206/208) < 1e-15
    assert q["verified_remaining"] == "NA"
    assert [v["matched"] for v in read(dest/"exclusions.tsv")] == ["true","false"]
    assert "Unmatched exclusions" in (dest/"WARNINGS.md").read_text()
    assert {r["cohort"]:int(r["people"]) for r in read(dest/"cohorts.tsv")} == Counter(people.values())
    assert named[0] in people and named[1] not in people
    return dict(people=len(people), observations=208, reported_retained=206, unresolved=1,
                verified_retained=None, unresolved_published_label=named[1])

def run(options, folder):
    source = folder / CORE
    source.write_bytes(obtain(CORE,options.source))
    driver = obtain("fit_gmm.py",options.source).decode()
    (folder / "fit_gmm.py").write_bytes(driver.encode())
    assert "tol = 1e-4, max_iters=500" in driver
    cls = runpy.run_path(str(source))["CoverageDistribution"]
    fits = []
    for i,(mu,rate,weight,last,start) in enumerate([
            (20,1.1,[.06,.03,.85,.05,.01],74,None),
            (33,1.9,[.10,.06,.79,.05],84,30.5),
            (16,2.4,[.15,.03,.62,.15,.05],60,16),
            (45,.4,[.05,.01,.9,.04],113,None)]):
        fits.append(compare(options,folder,cls,"case"+str(i),histogram(mu,rate,weight,last),start))
    bad = folder / "invalid.tsv"
    bad.write_text("0\t2\n2\t3\n")
    invoke(options,folder,"fit","bad",bad,expected=2)
    invoke(options,folder,"fit","absent",folder/"missing",expected=3)
    return dict(jar_sha256=digest(options.jar.read_bytes()), commit=REV,
                upstream_sha256={n:v[1] for n,v in SOURCES.items()}, fits=fits,
                cohort=cohort(options,folder), scope="Published cohort accounting and the v0.1 histogram model on synthetic counts.",
                diagnostics={"missing":3,"incomplete_bins":2})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","jar","java","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    opt = parser.parse_args()
    with tempfile.TemporaryDirectory() as td:
        report = run(opt, Path(td))
    with opt.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
