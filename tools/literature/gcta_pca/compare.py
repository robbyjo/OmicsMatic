# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native GCTA PCA with 1.94.1 on the project's synthetic GRMs."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import zipfile

FIXTURES = "src/test/resources/org/jlinalg/genetics/gcta1941-hardcall-originals.zip"
CAPTURES = "docs/literature/gcta-workflow-development/evidence.zip"
PREFIXES = ("normal-workflow-runs-1/windows21/pca", "normal-workflow-runs-1/linux21/pca",
            "initial-workflow-runs-1/pca", "handover-controls-1/original-replay-linux-bundle")
PINS = {
    FIXTURES: "b63f439d270705846520b47fc744d0064cb499b5c9fb0456c67a4390a595fd39",
    CAPTURES: "1e0a42aaa913df376ed20ff1e6b62cab3d88eaa076c7ca35d9a34cd822e97360",
    "gcta": "2529bccb2f685332f115726c3cb2bf8cab91f12ae3344a991e3a52d751bdb07e",
    "libomp.dll": "ee9ce7570217bbccf87d569eb06e71fe9ec246899d2b2fe4fd918215e29e1c79",
}


def check(test, message):
    if not test:
        raise ValueError(message)


def pinned(path, key):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    check(digest == PINS[key], f"Unexpected hash for {key}")
    return path


def run(folder, label, *command):
    with (folder / (label + ".log")).open("xb") as log:
        completed = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
    check(completed.returncode == 0, f"{label} failed, inspect {folder / (label + '.log')}")


def cases(root):
    with zipfile.ZipFile(pinned(root / FIXTURES, FIXTURES)) as z:
        table = csv.DictReader(io.StringIO(z.read("CASES.tsv").decode()), delimiter="\t")
        for item in table:
            if item["native_expected"] != "SUCCESS":
                continue
            case = item["case"]
            prefix = case + "/result.grm."
            ids = z.read(prefix + "id")
            n = len(ids.splitlines())
            yield case, ids, z.read(prefix + "bin"), min(20, n), z.read(prefix + "N.bin")
    # Last block has an exact repeated eigenvalue. The one-PC case cuts
    # through its leading eigenspace and needs the complete reference basis.
    for name, triangle, k in [
            ("signed", (1, .5, 1, 0, 0, -.5), 20),
            ("tie", (2, 1, 2, 0, 0, 3), 2),
            ("split-tie", (2, 1, 2, 0, 0, 3), 1),
            ("zero", (0, 0, 0, 0, 0, 0), 3),
            ("tiny", (1e-24, 0, -1e-24, 0, 0, 0), 3),
            ("extreme", (1e25, 3e24, 1e25, 0, 0, -4e24), 3)]:
        yield name, b"Z paired\nA paired\nA 003\n", struct.pack("<6f", *triangle), k, None


def read(prefix, ids, k):
    values = [float(v) for v in Path(str(prefix) + ".eigenval").read_text().splitlines()]
    rows = [r.split() for r in Path(str(prefix) + ".eigenvec").read_text().splitlines()]
    check(len(values) == len(ids) and all(math.isfinite(v) for v in values), "Incomplete spectrum")
    check(values == sorted(values, reverse=True), "Unsorted eigenvalues")
    check([r[:2] for r in rows] == ids and all(len(r) == k+2 for r in rows), "ID order or PC width")
    columns = [[float(row[2+j]) for row in rows] for j in range(k)]
    check(all(math.isfinite(x) for v in columns for x in v), "Nonfinite PC")
    return values, columns


def compare(prefix, original, ids, k, reference_k):
    vals, vecs = read(prefix, ids, k)
    expected, basis = read(original, ids, reference_k)
    scale = max(map(abs, vals + expected))
    # GCTA emits six significant digits. Test each value relative to its
    # own magnitude with a backward-error allowance for numerical zeros.
    for i, (x, y) in enumerate(zip(vals, expected)):
        check(abs(x-y) <= 5.1e-6*abs(y) + 1e-12*scale, f"Eigenvalue {i+1} differs: {x} vs {y}")
    worst = 0.0
    for i, u in enumerate(vecs):
        indices = [j for j in range(reference_k) if abs(vals[j]-vals[i]) <= 1e-12*scale]
        # Project onto the GCTA eigenspace. This compares isolated vectors
        # up to sign and does not require an arbitrary rotation for ties.
        weights = [math.fsum(x*y for x, y in zip(u, basis[j])) for j in indices]
        residual = math.hypot(*(x-math.fsum(w*basis[j][r] for w, j in zip(weights, indices))
                                for r, x in enumerate(u)))
        check(residual < 2e-5, f"PC {i+1} outside the reference subspace: {residual}")
        worst = max(worst, residual)
    return dict(samples=len(ids), components=k, reference_components=reference_k,
                max_spectral_error=max(abs(a-b) for a, b in zip(vals, expected)) / (scale or 1),
                max_projection_residual=worst)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "gcta", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[3]
    out = args.out.resolve()
    gcta = pinned(args.gcta.resolve(), "gcta")
    pinned(gcta.with_name("libomp.dll"), "libomp.dll")
    cli = [args.java, "-jar", args.jar.resolve(), "gcta-tools"]
    out.mkdir(parents=True, exist_ok=False)
    report = {"fits": {}, "historical": {}}
    for name, raw_ids, triangle, requested, counts in cases(root):
        folder = out / name
        folder.mkdir()
        ids = [line.split() for line in raw_ids.decode().splitlines()]
        k = min(len(ids), requested)
        reference_k = len(ids) if name == "split-tie" else k
        (folder / "matrix.grm.id").write_bytes(raw_ids)
        (folder / "matrix.grm.bin").write_bytes(triangle)
        grm = {"values": "matrix.grm.bin", "ids": "matrix.grm.id"}
        if counts is not None:
            grm["counts"] = "matrix.grm.N.bin"
            (folder / grm["counts"]).write_bytes(counts)
        request = dict(schema_version=1, mode="RUN", engine="native", model="PCA",
                       profile="GCTA-1.94.1", preparation_note="Synthetic PCA comparison",
                       grms=[grm], pca_components=requested, out="native")
        (folder / "native.json").write_text(json.dumps(request), encoding="utf8")
        run(folder, "native-run", *cli, "--request", "native.json")
        # Native RUN also performs a sealed, full-spectrum verification.
        run(folder, "original-run", gcta, "--grm", "matrix", "--pca",
            str(max(requested, reference_k)), "--thread-num", "1", "--out", "original")
        prefix = folder / "native/worker/result"
        row = compare(prefix, folder / "original", ids, k, reference_k)
        model = json.loads((folder / "native/model-objects.json").read_text(encoding="utf8"))
        check(model["components"] == k and model["requested_components"] == requested, "Wrong PC count")
        check(model["maximum_matrix_relative_residual"] < 1e-10 and
              model["orthonormality_maximum_error"] < 1e-10, f"{name} native fit failed precision checks")
        row.update(requested=requested, split=model["split_eigenspace"],
                   input_sha256=hashlib.sha256(triangle).hexdigest(),
                   native_residual=model["maximum_matrix_relative_residual"],
                   native_orthogonality_error=model["orthonormality_maximum_error"])
        if name == "signed":
            # Verify the adapter now accepts upstream truncation too.
            request.update(engine="original", runtime=str(gcta), out="adapter")
            (folder / "adapter.json").write_text(json.dumps(request), encoding="utf8")
            run(folder, "adapter-run", *cli, "--request", "adapter.json")
            warning = (folder / "adapter/WARNINGS.md").read_text(encoding="utf8")
            check("reduced to the sample count" in warning, "Missing component count diagnostic")
            compare(prefix, folder / "adapter/worker/result", ids, k, k)
            row["original_adapter"] = True
        report["fits"][name] = row
        print(name, k, flush=True)

    with zipfile.ZipFile(pinned(root / CAPTURES, CAPTURES)) as z:
        for index, name in enumerate(PREFIXES):
            base = "current/" + name + "/"
            saved = out / f"saved-{index}"
            saved.mkdir()
            for item in z.namelist():
                if item.startswith(base) and not item.endswith("/"):
                    file = (saved / item[len(base):]).resolve()
                    check(file.is_relative_to(saved), "Unexpected archive entry")
                    file.parent.mkdir(parents=True, exist_ok=True)
                    with file.open("xb") as f:
                        f.write(z.read(item))
            run(out, f"verify-{index}", *cli, "--verify", saved)
            report["historical"][name] = hashlib.sha256((saved / "capture-files.json").read_bytes()).hexdigest()
    check(len(report["fits"]) == 35 and report["fits"]["split-tie"]["split"], "Incomplete validation")
    data = (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    (out / "comparison.json").write_bytes(data)
    print("SHA256", hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
