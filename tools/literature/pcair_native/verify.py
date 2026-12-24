# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare complete, ordered PC-AiR outputs on controls. All files under --out are private."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "plink_genetic_pca"))
from panel import prepare, sha

REFERENCE = HERE / "reference.R"
EXAMPLE = ROOT / "examples/genesis-tools/inputs.zip"
KING_SHA = "bb536db9d357af51d92c626c981f235f9a6b03f5bbf325ad070122b3d1b0b483"
CUT = 2 ** -5.5
TOL = 1e-9


def rows(file):
    with file.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def error(left, right):
    a = np.asarray(left, dtype=float)
    b = np.asarray(right, dtype=float)
    assert a.shape == b.shape
    delta = float(np.max(np.abs(a-b), initial=0))
    assert delta < TOL, delta
    return delta


def compare(folder, native, oracle, k):
    fam = [line.split()[:2] for line in (folder / "cohort.fam").read_text(encoding="utf-8").splitlines()]
    bim = [line.split() for line in (folder / "cohort.bim").read_text(encoding="utf-8").splitlines()]
    n = len(fam)
    ids = list(range(1, n+1))
    obs, expected = [rows(path / "scores.tsv") for path in (native, oracle)]
    order = rows(oracle / "order.tsv")
    for table in (obs, expected, order):
        assert [int(r["index"]) for r in table] == ids
    assert [[r["fid"], r["iid"]] for r in obs] == fam
    assert [r["matrix_row"] for r in obs] == [r["matrix_row"] for r in order]
    assert sorted(int(r["matrix_row"]) for r in obs) == ids
    assert [r["subset"] for r in obs] == [r["subset"] for r in expected]
    assert all(r["subset"] in ("unrelated", "related") for r in obs)
    fit = np.array([r["subset"] == "unrelated" for r in obs])
    u = int(fit.sum())
    pcs = ["PC" + str(j+1) for j in range(k)]
    for table in (obs, expected):
        assert [name for name in table[0] if name.startswith("PC")] == pcs
    actual, control = [np.array([[r[p] for p in pcs] for r in table], float) for table in (obs, expected)]
    # Fix signs only from the fitting rows. Preserve the reference axis and sample order.
    control *= np.sign(np.sum(actual[fit]*control[fit], axis=0))

    kin = np.empty((n, n))
    records = rows(native / "kinship.tsv")
    assert len(records) == n*(n+1)//2
    for i in range(n):
        for j in range(i+1):
            rec = records[i*(i+1)//2+j]
            assert (int(rec["row"]), int(rec["column"])) == (i+1, j+1)
            kin[i,j] = kin[j,i] = float(rec["kinship"])
    kin_delta = error(kin, np.loadtxt(oracle / "kinship.tsv"))

    quality = rows(native / "variant-qc.tsv")
    assert [int(r["index"]) for r in quality] == list(range(1, len(bim)+1))
    assert [[r["variant"], r["A1"], r["A2"]] for r in quality] == [[p[1], *p[4:]] for p in bim]
    selected = [int(r["index"]) for r in quality if r["pca_qc"] == "SELECTED_AFTER_QC"]
    assert selected == [int(r["index"]) for r in rows(oracle / "variants.tsv")]
    # Independently unpack all BED rows and recompute unrelated-only frequencies.
    packed = np.fromfile(folder / "cohort.bed", dtype=np.uint8)
    assert bytes(packed[:3]) == b"\x6c\x1b\x01"
    idx = np.arange(n)
    code = (packed[3:].reshape(len(bim), -1)[:,idx//4] >> (2*(idx % 4))) & 3
    dosage = np.array([2, np.nan, 1, 0])[code]
    calls = np.isfinite(dosage[:,fit]).sum(axis=1)
    assert [int(r["unrelated_called"]) for r in quality] == calls.tolist()
    error([r["unrelated_missing_rate"] for r in quality], 1-calls/u)
    dos = dosage[np.array(selected)-1]
    p = np.nanmean(dos[:,fit], axis=1)/2
    error([quality[i-1]["unrelated_frequency"] for i in selected], p)
    coverage = np.isfinite(dos).sum(axis=0)
    assert [int(r["observed"]) for r in obs] == coverage.tolist()
    assert [r["coverage"] for r in obs] == [
        "NO_OBSERVATIONS" if c == 0 else "COMPLETE" if c == len(dos) else "PARTIAL" for c in coverage]
    z = np.nan_to_num((dos-2*p[:,None]) / np.sqrt(2*p*(1-p))[:,None])
    basis = z[:,fit]
    cross = (z.T @ basis) * ((u-1)/np.sum(basis*basis))
    eigen, prop = [], []
    for path in (native, oracle):
        vals = rows(path / "eigenvalues.tsv")
        assert [int(r["component"]) for r in vals] == list(range(1, k+1))
        eigen.append(np.array([r["eigenvalue"] for r in vals], float))
        prop.append(np.array([r["proportion"] for r in vals], float))
    assert (eigen[0] > 0).all()
    error(prop[0], eigen[0]/(u-1))
    error(actual[fit].T @ actual[fit], np.eye(k))
    return dict(people=n, unrelated=u, projected=n-u, components=k, markers=len(bim),
                retained=len(selected), no_observations=int((coverage == 0).sum()),
                maximum_absolute_error=dict(kinship=kin_delta, eigenvalue=error(*eigen),
                    proportion=error(*prop), fitted=error(actual[fit], control[fit]),
                    projected=error(actual[~fit], control[~fit]),
                    direct_product=error(actual, cross @ actual[fit] / eigen[0])))


def exercise(args):
    out = args.out.resolve()
    out.mkdir(mode=0o700)
    env = dict(os.environ, LC_ALL="C", LANG="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               TEMP=str(out), TMP=str(out), TMPDIR=str(out))
    controls = {}
    blocked = {}

    def invoke(command, cwd, code=0):
        result = subprocess.run(command, cwd=cwd, env=env, capture_output=True, timeout=420)
        if result.returncode != code:
            raise RuntimeError(f"Expected {code}, got {result.returncode}. "
                               f"See private logs {result.stdout[-600:]!r} {result.stderr[-1200:]!r}")
        return result.stderr

    def case(label, folder, mode, k=10, maf=.005, missing=.01, kin=CUT, div=-CUT, failure=0):
        native, oracle = out / (label+"-java"), out / (label+"-r")
        cmd = [args.java, "-jar", args.jar.resolve(), "genesis-tools", "pcair",
               "--source", mode, "--bfile", folder / "cohort", "--components", str(k),
               "--maf", str(maf), "--missing-rate", str(missing), "--kinship-threshold", str(kin),
               "--divergence-threshold", str(div), "--out", native, "--no-log", "--no-config"]
        if mode == "matrix":
            cmd += ["--matrix-samples", folder / "matrix-samples.tsv", "--kinship", folder / "kinship.values.tsv"]
        elif mode == "kin-file":
            cmd += ["--kin-file", folder / "cohort.kin"]
        log = invoke(cmd, out, failure)
        assert json.loads((native / "analysis-status.json").read_bytes())["exit_code"] == failure
        warning = (native / "WARNINGS.md").read_bytes()
        if failure:
            marker = {2: b"FAIL2", 3: b"SKIP3"}[failure]
            assert marker in log and marker in warning and not list(native.glob("*.tsv"))
            blocked[label] = marker.decode()
            if label != "one-axis":
                return
        err = invoke([args.rscript, "--vanilla", REFERENCE, args.library.resolve(), folder, oracle,
                      str(k), mode, str(maf), str(missing), str(kin), str(div)], out, 1 if failure else 0)
        if failure:
            assert b"collapsed or incomplete scores" in err and not oracle.exists()
            return
        checks = compare(folder, native, oracle, k)
        if checks["no_observations"]:
            assert b"NO_OBSERVATIONS" in warning
        controls[label] = dict(source=mode, maf=maf, missing_rate=missing,
                               kinship_threshold=kin, divergence_threshold=div, **checks)
        print(label, checks, flush=True)

    fixture = out / "fixture"
    fixture.mkdir()
    with zipfile.ZipFile(EXAMPLE) as bundle:
        for name in ("cohort.bed", "cohort.bim", "cohort.fam", "kinship.values.tsv", "matrix-samples.tsv"):
            (fixture / name).write_bytes(bundle.read(name))
    case("computed", fixture, "king")
    case("supplied", fixture, "matrix")
    case("thresholds", fixture, "matrix", k=20, maf=.05, missing=.05, kin=.044, div=-.044)
    case("one-axis", fixture, "matrix", k=1, failure=2)
    case("absent-input", fixture, "kin-file", failure=3)

    # A relative with no calls must not change the fit when the supplied relationships are fixed.
    empty = out / "empty"
    shutil.copytree(fixture, empty)
    bed = bytearray((empty / "cohort.bed").read_bytes())
    for pos in range(3, len(bed), 16):
        bed[pos] = (bed[pos] & 252) | 1
    (empty / "cohort.bed").write_bytes(bed)
    case("no-coverage", empty, "matrix")
    assert controls["no-coverage"]["no_observations"] == 1
    alone = out / "alone"
    shutil.copytree(fixture, alone)
    with (alone / "kinship.values.tsv").open("w", newline="\n") as stream:
        stream.write("row\tcolumn\tvalue_hex\n")
        for i in range(1,65):
            for j in range(1,65):
                stream.write(f"{i}\t{j}\t{(.5 if i == j else 0.).hex()}\n")
    case("no-relatives", alone, "matrix")
    assert controls["no-relatives"]["projected"] == 0

    # Anonymous single-family data. Compare both complete sparse-block and actual reports.
    common = out / "common"
    common.mkdir()
    for ext in ("bed", "bim"):
        shutil.copyfile(fixture / ("cohort."+ext), common / ("cohort."+ext))
    ids = ["S"+str(i) for i in range(1,65)]
    (common / "cohort.fam").write_bytes("".join("0 "+s+" 0 0 1 -9\n" for s in ids).encode())
    block = {(25,0): .2, (3,2): .25, (38,5): -.04, (26,25): .15}
    with (common / "cohort.kin").open("w", newline="\n") as stream:
        stream.write("FID\tID1\tID2\tN_SNP\tZ0\tPhi\tHetHet\tIBS0\tKinship\tError\n")
        for i in range(64):
            for j in range(i):
                stream.write(f"0\t{ids[i]}\t{ids[j]}\t512\t0\t0\t0\t0\t{block.get((i,j),0)}\t0\n")
    case("blocks", common, "kin-file")
    if args.king:
        if sha(args.king) != KING_SHA:
            raise ValueError("Expected the checked Windows KING 2.2.7 executable")
        invoke([args.king.resolve(), "-b", "cohort.bed", "--kinship", "--cpus", "1",
                "--prefix", "actual"], common)
        shutil.copyfile(common / "actual.kin", common / "cohort.kin")
        case("king227", common, "kin-file")
    else:
        blocked["king227"] = "SKIP3"
        print("WARNING SKIP3. Supply --king with the checked KING 2.2.7 binary for the executable comparison.",
              file=sys.stderr)
    report = common / "cohort.kin"
    report.write_bytes(b"".join(report.read_bytes().splitlines(keepends=True)[:-1]))
    case("incomplete-report", common, "kin-file", failure=2)

    panel = out / "panel"
    panel_meta = prepare(args.inputs, panel)
    for ext in ("bed", "bim", "fam"):
        shutil.copyfile(panel / ("panel."+ext), panel / ("cohort."+ext))
    case("chromosome1", panel, "king", k=20)
    assert controls["chromosome1"]["people"] == 489
    assert controls["chromosome1"]["markers"] == 2839
    validation = dict(controls=controls, checks=blocked, tolerance=TOL, reference_sha256=sha(REFERENCE),
                      fixture_sha256=sha(EXAMPLE), verifier_sha256=sha(Path(__file__)),
                      panel_script_sha256=sha(HERE.parent / "plink_genetic_pca/panel.py"),
                      panel_inputs=panel_meta["sha256"], king_binary_sha256=KING_SHA if args.king else None,
                      historical_cohort_reproduced=False)
    (out / "checked.json").write_text(json.dumps(dict(jar_sha256=sha(args.jar), validation=validation),
                                                 indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required. Run Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--king", type=Path)
    for flag in ("jar", "library", "inputs", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    exercise(parser.parse_args())
