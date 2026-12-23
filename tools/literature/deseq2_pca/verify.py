"""Regenerate original R controls or verify a packaged Java implementation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree as ET

import numpy as np

import studies
from independent import eigensystem, matrix, maximum, tables

HERE = Path(__file__).resolve().parent
CASES = {
    "vst": ("cell,state", 500, (1, 2)),
    "higher": ("donor", 1200, (4, 2)),
    "adjusted": ("state,cell", 500, (1, 2)),
    "small": ("condition", 6, (2, 1)),
    "clamp": ("condition", 500, (1, 2)),
    "flat": ("condition", 500, (1, 2)),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(path, doc):
    with path.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, indent=2, allow_nan=False)
        f.write("\n")


def prepare(opt):
    base = opt.controls
    base.mkdir()
    study = studies.prepare(opt.counts, opt.scripts, base)
    subprocess.run([opt.rscript, "--vanilla", HERE / "reference.R"], cwd=base,
                   check=True, timeout=900)
    save(base / "controls.json", dict(studies=study, reference_sha256=sha(HERE / "reference.R"),
                                     tables={f.name: sha(f) for f in sorted(base.glob("*.tsv"))}))


def invoke(opt, name, *args, expected=0):
    dest = opt.out / name
    flags = [] if args[0] == "limma-tools" else ["--no-config", "--no-log"]
    p = subprocess.run([opt.java, "-Xmx2g", "-jar", opt.jar, *args, "--out", dest,
                        *flags], capture_output=True, timeout=600)
    assert p.returncode == expected, (name, p.returncode, p.stderr[-780:])
    state = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    assert state["exit_code"] == expected
    if expected:
        tag = "SKIP3" if expected == 3 else "FAIL2"
        assert tag in (dest / "WARNINGS.md").read_text(encoding="utf-8") and tag.encode() in p.stderr
        assert not list(dest.glob("*.tsv")) and not (dest / "pca.svg").exists()
    return dest


def numeric(rows, start=0, stop=None):
    return np.asarray([v[start:stop] for v in rows[1:]], dtype=float)


def verify_one(opt, name, path, meta):
    group, ntop, pcs = CASES[name]
    args = ["--matrix", path, "--metadata", meta]
    if group != "condition":
        args.extend(["--intgroup", group])
    if ntop != 500:
        args.extend(["--ntop", str(ntop)])
    if pcs != (1, 2):
        args.extend(["--pcs", ",".join(map(str, pcs))])
    out = invoke(opt, name, "deseq2-normalize", "pca", *args)
    samples, ids, assay = matrix(path)
    axes = [f"PC{j}" for j in pcs]
    outputs, ref = {}, {}
    for key in ("scores", "variance", "loadings"):
        outputs[key] = list(tables(out / (key + ".tsv")))
        ref[key] = list(tables(opt.controls / f"{name}-{key}.tsv"))
        assert len(outputs[key]) == len(ref[key])
    score, expected = outputs["scores"], ref["scores"]
    assert score[0][:4] == expected[0][:4] == axes + ["group", "name"]
    assert score[0][4:] == ["meta." + key for key in expected[0][4:]]
    assert [r[2:] for r in score[1:]] == [r[2:] for r in expected[1:]]
    assert [r[3] for r in score[1:]] == samples
    svg = ET.parse(out / "pca.svg")
    points = svg.findall(".//{*}circle")
    assert [p.find("{*}title").text for p in points] == [r[3]+" · "+r[2] for r in score[1:]]
    coords = numeric(score, 0, 2)
    extent = np.max(np.abs(coords)) or 1.
    xy = np.asarray([(p.attrib["cx"], p.attrib["cy"]) for p in points], dtype=float)
    assert maximum(xy, [386, 338] + coords/extent * [240, -240]) < 1e-9
    var, original = outputs["variance"], ref["variance"]
    assert [r[0] for r in var] == [r[0] for r in original] == ["pc", *axes]
    frac = numeric(var, 2).ravel()
    load, rotation = outputs["loadings"], ref["loadings"]
    assert load[0] == rotation[0] and load[0][-2:] == axes
    assert [r[:2] for r in load] == [r[:2] for r in rotation]
    selected = [int(r[1])-1 for r in load[1:]]
    assert len(selected) == min(ntop,len(ids)) and [ids[j] for j in selected] == [r[0] for r in load[1:]]
    target = numeric(expected, 0, 2)
    signs = np.where((coords * target).sum(axis=0) < 0, -1, 1)
    errors = dict(fraction=maximum(frac, numeric(original, 2).ravel()),
                  variance=maximum(numeric(var, 1, 2), numeric(original, 1, 2)),
                  feature_stats=maximum(numeric(load, 2, 4), numeric(rotation, 2, 4)),
                  score=maximum(coords * signs, target))
    if name == "flat":
        # Every rotation spans a null space. Direction and sign are undefined.
        assert np.isnan(frac).all() and "ZERO VARIANCE" in (out / "WARNINGS.md").read_text()
    else:
        errors["loadings"] = maximum(numeric(load, 4) * signs, numeric(rotation, 4))
    assert errors["fraction"] < 1e-10 and max(errors.values()) < 1e-7, (name, errors)
    return dict(samples=len(samples), features=len(ids), selected=len(selected), groups=group,
                pcs=pcs, fractions=[float(z) if np.isfinite(z) else None for z in frac],
                max_abs=errors, independent=eigensystem(assay,coords,selected,pcs,frac))


def compare_matrices(actual, original):
    columns, genes, values = matrix(actual)
    c, g, ref = matrix(original)
    assert genes == g and columns == c and ref.shape == (61852,96)
    error = maximum(values,ref)
    assert error < 1e-9, (actual, error)
    return error

def verify(opt):
    root = opt.controls
    controls = json.loads((root / "controls.json").read_text(encoding="utf-8"))
    assert controls["reference_sha256"] == sha(HERE / "reference.R")
    assert controls["tables"] == {f.name: sha(f) for f in sorted(root.glob("*.tsv"))}
    assert controls["studies"]["counts_sha256"] == studies.COUNTS_SHA256
    assert controls["studies"]["scripts_sha256"] == studies.SCRIPTS_SHA256
    opt.out.mkdir()
    v = invoke(opt, "transform", "deseq2-normalize", "vst", "--counts", root / "counts.tsv",
               "--trend", root / "trend.tsv") / "vst.tsv"
    errors = {"vst": compare_matrices(v,root / "vst.tsv")}
    # The limma command uses feature_id instead of gene. Change only the header.
    source = opt.out / "limma-input.tsv"
    import shutil
    with v.open("rb") as r, source.open("xb") as w:
        assert r.read(5) == b"gene\t"
        w.write(b"feature_id\t")
        shutil.copyfileobj(r,w)
    a = invoke(opt, "batch", "limma-tools", "remove-batch", "--matrix", source,
               "--batch", root / "batch.tsv") / "adjusted.tsv"
    errors["adjusted"] = compare_matrices(a,root / "adjusted.tsv")
    results = {}
    for name, path in zip(CASES, (v, v, a, root/"small.tsv", root/"small.tsv", root/"flat.tsv"), strict=True):
        meta = root / ("metadata.tsv" if name in ("vst", "higher", "adjusted") else "small-meta.tsv")
        results[name] = verify_one(opt, name, path, meta)
    failures = {}
    for name, args, code in (
            ("missing", ["--metadata", root/"absent.tsv"], 3),
            ("misaligned", ["--metadata", root/"metadata.tsv"], 2),
            ("unknown", ["--metadata", root/"small-meta.tsv", "--intgroup", "absent"], 2),
            ("repeated", ["--metadata", root/"small-meta.tsv", "--pcs", "2,2"], 2),
            ("insufficient", ["--metadata", root/"small-meta.tsv", "--ntop", "2", "--pcs", "1,3"], 2)):
        invoke(opt, name, "deseq2-normalize", "pca", "--matrix", root / "small.tsv", *args, expected=code)
        failures[name] = code
    save(opt.out/"checked.json", dict(jar_sha256=sha(opt.jar), studies=controls["studies"],
         cases=results, matrix_max_abs=errors, recovery=failures, verifier_sha256=sha(Path(__file__)),
         reference_sha256=controls["reference_sha256"], independent_sha256=sha(HERE/"independent.py"),
         studies_sha256=sha(HERE/"studies.py"), numpy=np.__version__))
    print("Verified six PCA results and five unsuccessful requests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", required=True, type=Path)
    parser.add_argument("--counts", type=Path)
    parser.add_argument("--scripts", type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    opt = parser.parse_args()
    if opt.counts or opt.scripts:
        if not (opt.counts and opt.scripts):
            parser.error("Provide both --counts and --scripts for fresh controls")
        prepare(opt)
    verify(opt)
