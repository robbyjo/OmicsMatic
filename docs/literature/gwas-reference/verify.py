"""Check reference-panel selection and LD against generated probabilities and optional QCTOOL output."""
import argparse
import hashlib
import json
import struct
import subprocess
import tempfile
from pathlib import Path
import zlib

import numpy as np
from bgen_reader import open_bgen


def word(text, wide=False):
    data = text.encode()
    return struct.pack("<I" if wide else "<H", len(data)) + data


def fixture(folder, n, m, external):
    folder.mkdir(exist_ok=True)
    rng = np.random.default_rng(130619)
    ids = ["S%06d" % i for i in range(n)]
    keep = np.arange(n)[np.arange(n) % 6 != 1]
    # Explicitly fix the large test at the autosomal reference-panel size.
    keep = keep[:50000]
    (folder / "keep").write_text("\n".join(ids[i] for i in keep[::-1]) + "\n")
    (folder / "raw.sample").write_text("ID_1 ID_2 missing\n0 0 0\n" +
                                       "".join(f"{x} {x} 0\n" for x in ids))
    block = b""
    if not external:
        data = b"".join(word(x) for x in ids)
        block = struct.pack("<II", len(data) + 8, n) + data
    prob = np.empty((len(keep), m, 3))
    rows = []
    with (folder / "raw.bgen").open("wb") as f:
        flags = 9 | (0 if external else 0x80000000)
        f.write(struct.pack("<IIII4sI", 20 + len(block), 20, m, n, b"bgen", flags) + block)
        for j in range(m):
            f.write(word(f"internal{j}") + word(f"rs{j+1000}") + word("01"))
            f.write(struct.pack("<IH", j + 12000, 2) + word("A", True) + word("C", True))
            # Exact 8-bit genotype probabilities, including certain and missing calls.
            p = rng.multinomial(255, [.47, .28, .25], size=n)
            p[0::7] = (255, 0, 0)
            p[3::17] = (0, 0, 255)
            missing = (np.arange(n) + j) % 73 == 6
            p[missing] = 0
            prob[:, j] = p[keep] / 255.0
            prob[missing[keep], j] = np.nan
            payload = struct.pack("<IHBB", n, 2, 2, 2)
            payload += np.where(missing, 130, 2).astype("u1").tobytes()
            payload += bytes([0, 8]) + p[:, :2].astype("u1").tobytes()
            compressed = zlib.compress(payload)
            f.write(struct.pack("<II", len(compressed)+4, len(payload)) + compressed)
            a = "C A" if j % 3 == 0 else "A C"
            rows.append(f"rs{j+1000} 01 {j+12000} {a}\n")
    (folder / "region.z").write_text("rsid chromosome position allele1 allele2\n" +
                                     "".join(rows[::-1]))
    return [ids[i] for i in keep], prob


def read(path, ids, prob, check_ids=True, tol=1e-12):
    with open_bgen(path, verbose=False) as b:
        got = b.read()
        if check_ids and list(b.samples) != ids:
            raise ValueError("BGEN sample order differs")
        if list(b.rsids) != [f"rs{j+1000}" for j in range(prob.shape[1])]:
            raise ValueError("BGEN variant order differs")
        np.testing.assert_allclose(got, prob, rtol=0, atol=tol, equal_nan=True)
        return float(np.nanmax(np.abs(got - prob)))


def compare(folder, command, label, n, m, external, original=None):
    ids, prob = fixture(folder, n, m, external)
    panel = folder / label
    args = ["qctool", "--no-config", "--no-log", "subset", "--bgen", "raw.bgen", "--include", "keep", "--out", label]
    if external:
        args += ["--sample", "raw.sample"]
    subprocess.run(command + args, cwd=folder, check=True)
    diff = read(panel / "panel.bgen", ids, prob)
    ld = folder / (label + "-ld")
    subprocess.run(command + ["ldstore-tools", "from-bgen", "--bgen", panel / "panel.bgen",
                   "--z", "region.z", "--out", ld, "--threads", "2", "--n-samples", str(len(ids))],
                   cwd=folder, check=True)
    dosage = prob[:, :, 1] + 2*prob[:, :, 2]
    dosage[:, ::3] = 2 - dosage[:, ::3]
    filled = np.where(np.isnan(dosage), np.nanmean(dosage, axis=0), dosage)
    expected = np.corrcoef(filled[:, ::-1].T)
    actual = np.loadtxt(ld / "matrix.ld")
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    np.testing.assert_array_equal(actual, actual.T)
    lines = (ld / "variants.tsv").read_text().splitlines()[1:]
    if [line.split()[0] for line in lines] != [f"rs{j+1000}" for j in reversed(range(m))]:
        raise ValueError("LD matrix order differs")
    result = dict(input_samples=n, selected=len(ids), variants=m, probabilities=int(prob.size),
                  missing=int(np.isnan(dosage).sum()), max_probability_error=diff,
                  matrix_cells=m*m, max_ld_error=float(np.max(np.abs(actual-expected))))
    if original is not None:
        ref = folder / "original.bgen"
        subprocess.run([original, "-g", "raw.bgen", "-s", "raw.sample", "-incl-samples", "keep",
                        "-og", ref, "-os", "original.sample"], cwd=folder, check=True)
        original_ids = [r.split()[0] for r in (folder / "original.sample").read_text().splitlines()[2:]]
        if original_ids != ids:
            raise ValueError("Original QCTOOL selected different samples")
        result["qctool_max_error"] = read(ref, ids, prob, False, 1/65535)
    return result



def chain(folder, command):
    """Check variant selection, a seeded draw and LD as one workflow."""
    source = folder / "oxford"
    dest = folder / "chain"
    dest.mkdir()
    marker_ids = [f"rs{i+1000}" for i in range(2, 26, 3)]
    (dest / "rsids").write_text("\n".join(marker_ids[::-1]) + "\n")
    all_ids = [row.split()[0] for row in (source / "raw.sample").read_text().splitlines()[2:]]
    (dest / "eligible").write_text("\n".join(all_ids) + "\n")
    header, *lines = (source / "region.z").read_text().splitlines()
    rows = [r for r in lines if r.split()[0] in marker_ids]
    (dest / "selected.z").write_text("\n".join([header, *rows]) + "\n")
    def execute(*args):
        subprocess.run([*command, *args], cwd=dest, check=True)

    execute("bgenix", "index", "--input", source / "raw.bgen", "--out", "idx")
    execute("bgenix", "extract", "--input", source / "raw.bgen", "--index", "idx/data.bgen.bgi",
            "--include-rsids", "rsids", "--out", "markers")
    execute("qctool", "subset", "--no-config", "--no-log", "--bgen", "markers/data.bgen",
            "--include", "eligible", "--draw", "50000", "--seed", "9724",
            "--sample", source / "raw.sample", "--out", "panel")
    execute("bgenix", "index", "--input", "panel/panel.bgen", "--out", "selected-index")
    execute("ldstore-tools", "from-bgen", "--bgen", "panel/panel.bgen", "--z", "selected.z",
            "--n-samples", "50000", "--threads", "2", "--out", "ld")
    with open_bgen(source / "raw.bgen", verbose=False) as a, open_bgen(
            dest / "panel/panel.bgen", verbose=False) as b:
        if list(b.rsids) != marker_ids:
            raise ValueError("Unexpected variant sequence after extraction")
        selection = set(b.samples)
        pos = [i for i, name in enumerate(all_ids) if name in selection]
        if len(pos) != 50000 or [all_ids[i] for i in pos] != list(b.samples):
            raise ValueError("Draw size or order changed")
        expected = a.read()[pos][:, 2:26:3, :]
        np.testing.assert_array_equal(b.read(), expected)
    # Indices 2, 5, ... all retain the original A,C orientation in this fixture.
    dosage = expected[:, :, 1] + 2*expected[:, :, 2]
    reference = np.corrcoef(np.where(np.isnan(dosage), np.nanmean(dosage, axis=0), dosage)[:, ::-1].T)
    actual = np.loadtxt(dest / "ld/matrix.ld")
    np.testing.assert_allclose(actual, reference, rtol=0, atol=1e-10)
    return dict(eligible=len(all_ids), selected=len(pos), variants=len(marker_ids), seed=9724,
                ordered_probabilities=int(expected.size), matrix_cells=int(actual.size),
                max_ld_error=float(np.max(np.abs(actual-reference))))


def fixture_check(source, dest, command):
    """Check an existing REGENIE input with its original marker encoding."""
    dest.mkdir()
    with open_bgen(source, verbose=False, metadata_filepath=dest / "source.meta") as b:
        indices = np.arange(len(b.samples))
        chosen = indices[indices % 5 != 2]
        ids = b.samples[chosen]
        (dest / "keep").write_text("\n".join(ids[::-1]) + "\n")
        subprocess.run(command + ["qctool", "subset", "--no-config", "--no-log", "--bgen", source,
                       "--include", "keep", "--compression", "zstd", "--out", "panel"],
                       cwd=dest, check=True)
        original = b.read()[chosen, :, :]
        with open_bgen(dest / "panel/panel.bgen", verbose=False) as p:
            np.testing.assert_array_equal(p.samples, ids)
            for field in ("rsids", "chromosomes", "allele_ids", "positions"):
                np.testing.assert_array_equal(getattr(b, field), getattr(p, field))
            np.testing.assert_array_equal(original, p.read())
        dosage = original[:, :, 1] + 2 * original[:, :, 2]
        j = np.where(np.std(dosage, axis=0) > 0)[0][::-1][:128]
        if len(j) < 2:
            raise ValueError("Too few polymorphic markers")
        col = dosage[:, j].copy()
        lines = ["rsid chromosome position allele1 allele2"]
        for i, variant in enumerate(j):
            a1, a2 = b.allele_ids[variant].split(",")
            if i % 2:
                a1, a2 = a2, a1
                col[:, i] = 2 - col[:, i]
            lines.append(f"{b.rsids[variant]} {b.chromosomes[variant]} {b.positions[variant]} {a1} {a2}")
        (dest / "fixture.z").write_text("\n".join(lines) + "\n")
    subprocess.run(command + ["ldstore-tools", "from-bgen", "--bgen", "panel/panel.bgen", "--z",
                   "fixture.z", "--out", "ld"], cwd=dest, check=True)
    expected = np.corrcoef(col.T)
    actual = np.loadtxt(dest / "ld/matrix.ld")
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    return dict(input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), selected=len(ids),
                variants=int(original.shape[1]), ordered_probabilities=int(original.size),
                matrix_cells=int(actual.size), max_ld_error=float(np.max(np.abs(actual-expected))))

def run(root, command, original):

    report = {name: compare(root / name, command, "panel", n, m, external, original)
            for name, n, m, external in [("embedded", 127, 27, False), ("oxford", 60000, 32, True)]}
    report["chain"] = chain(root, command)
    fixtures = Path(__file__).resolve().parents[3] / "src/test/resources/regenie"
    for filename in ["example.bgen", "example_3chr.bgen"]:
        report[filename] = fixture_check(fixtures / filename, root / (filename + "-run"), command)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("--original", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        print(json.dumps(run(Path(tmp), ["java", "-Xmx2300m", "-jar", args.jar.resolve()], args.original.resolve() if args.original else None), indent=2))
