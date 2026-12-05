"""Convert the released Vireo 0.5.8 cellSNP example into paired VarTrix coordinates."""
import argparse
import gzip
import hashlib
import json
import tarfile
from pathlib import Path


def sha(data):
    return hashlib.sha256(data).hexdigest()


def matrix(data):
    lines = iter(data.decode("ascii").splitlines())
    if next(lines) != "%%MatrixMarket matrix coordinate integer general":
        raise ValueError("Expected integer coordinate matrix")
    numbers = (tuple(map(int, line.split())) for line in lines if line and not line.startswith("%"))
    rows, cols, nnz = next(numbers)
    entries = {}
    for row, col, count in numbers:
        if not (1 <= row <= rows and 1 <= col <= cols) or count < 0 or (row, col) in entries:
            raise ValueError("Invalid or repeated public example coordinate")
        entries[row, col] = count
    if len(entries) != nnz:
        raise ValueError("Entry count mismatch")
    return (rows, cols), entries


def prepare(archive, receipt, out):
    manifest = json.loads(receipt.read_text())
    if sha(archive.read_bytes()) != manifest["sha256"]:
        raise ValueError("Unexpected public reference archive")
    members = manifest["public_example_files"]
    with tarfile.open(archive) as t:
        contents = {}
        for suffix in ["tag.AD.mtx", "tag.DP.mtx", "samples.tsv", "base.vcf.gz"]:
            expected = members["data/cellSNP_mat/cellSNP." + suffix]
            data = t.extractfile(expected["member"]).read()
            if sha(data) != expected["sha256"] or len(data) != expected["bytes"]:
                raise ValueError(f"Unexpected member: {suffix}")
            contents[suffix] = data
    shape, depth = matrix(contents["tag.DP.mtx"])
    alt_shape, alt = matrix(contents["tag.AD.mtx"])
    barcodes = contents["samples.tsv"].decode().splitlines()
    variants = [s for s in gzip.decompress(contents["base.vcf.gz"]).splitlines() if s and not s.startswith(b"#")]
    if shape != alt_shape or shape != (len(variants), len(barcodes)) or len(set(barcodes)) != len(barcodes):
        raise ValueError("Mismatched variant or barcode axes")
    coordinates = sorted(depth.keys() | alt.keys())
    if any(alt.get(k, 0) > depth.get(k, 0) for k in coordinates):
        raise ValueError("Alternate count exceeds reference plus alternate depth")
    out.mkdir()
    for name, values in [("ref.mtx", (depth.get(k, 0) - alt.get(k, 0) for k in coordinates)),
                         ("alt.mtx", (alt.get(k, 0) for k in coordinates))]:
        with (out / name).open("x", newline="\n") as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n%\n")
            f.write(f"{shape[0]} {shape[1]} {len(coordinates)}\n")
            for (row, col), value in zip(coordinates, values):
                f.write(f"{row} {col} {value}\n")
    (out / "barcodes.tsv").write_bytes(contents["samples.tsv"])
    (out / "cellSNP.base.vcf.gz").write_bytes(contents["base.vcf.gz"])
    report = {"source_archive_sha256": manifest["sha256"], "source_gcs_generation": manifest["generation"],
              "variant_rows": shape[0], "barcode_columns": shape[1],
              "synchronized_entries_per_matrix": len(coordinates),
              "ref_only_entries": sum(depth.get(k, 0) > 0 and alt.get(k, 0) == 0 for k in coordinates),
              "alt_only_entries": sum(0 < alt.get(k, 0) == depth.get(k, 0) for k in coordinates),
              "biallelic_depth": sum(depth.values()), "alt_count": sum(alt.values()),
              "conversion": "ALT=AD; REF=DP-AD; OTH excluded; both matrices use the same sorted union with explicit zero counts"}
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("reference_receipt", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    print(json.dumps(prepare(a.archive, a.reference_receipt, a.out), indent=2))
