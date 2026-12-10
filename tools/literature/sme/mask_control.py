"""Test SME mask files against an independent genomic-interval calculation on P242's released BIM."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import h5py


def digest(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def main(jar, bim, out):
    if digest(bim) != "5b32ecb5db1691339ca06677364a80f425967f7b491fd145fbf58bc8b067a36a":
        raise ValueError("Use test.bim from the original P242 software deposit.")
    out.mkdir()
    annotation = [("1", 0, 10), ("1", 7, 30), ("2", 60, 90)]
    blocks = [("1", 0, 4), ("1", 4, 9), ("2", 85, 92)]
    focal_ids = "rs1 rs4 rs5 rs50 rs51 rs92 rs100".split()
    loci = [(r[0], r[1], int(r[3])) for r in (line.split() for line in bim.read_text().splitlines())]
    def covers(region, locus):
        chrom, start, end = region
        return chrom == locus[0] and start < locus[2] <= end
    def write(name, contents):
        path = out / name
        path.write_text(contents)
        return str(path)
    def bed(name, regions):
        return write(name, "".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in regions))
    a = bed("annotation.bed", annotation)
    b = bed("ld.bed", blocks)
    focals = write("focals.txt", "\n".join(focal_ids) + "\n")
    annotated = [i for i, loc in enumerate(loci) if any(covers(reg, loc) for reg in annotation)]
    ids = write("included.txt", "".join(loci[i][1] + "\n" for i in reversed(annotated)))
    configs = {"combined": (["--include-bed", a, "--ld-blocks", b], True, True),
               "equivalent-ids": (["--include-variants", ids, "--ld-blocks", b], True, True),
               "functional": (["--include-bed", a], True, False),
               "ld-only": (["--ld-blocks", b], False, True)}
    checks = {}
    for name, (flags, functional, has_ld) in configs.items():
        result = out / name
        subprocess.run(["java", "-jar", str(jar), "sme", "mask", "--bim", str(bim),
                        "--variants", focals, *flags, "--out", str(result)], check=True)
        hs = result / "mask.h5"
        with (result / "focal-counts.tsv").open() as stream:
            counts = list(csv.DictReader(stream, delimiter="\t"))
        assert [r["variant"] for r in counts] == focal_ids
        included = annotated if functional else list(range(len(loci)))
        examined = 0
        with h5py.File(hs, "r") as handle:
            groups = ["gxg", "ld"] if functional else ["ld"]
            assert sorted(handle) == groups
            expected_keys = {str(i) for i, loc in enumerate(loci) if loc[1] in focal_ids}
            for group in groups:
                assert set(handle[group]) == expected_keys
            for row in counts:
                i = int(row["bim_index_0"])
                assert row["variant"] == loci[i][1]
                region = next((block for block in blocks if has_ld and covers(block, loci[i])), None)
                excluded = [j for j, loc in enumerate(loci) if covers(region, loc)] if region else [i]
                overlap = len(set(included).intersection(excluded))
                assert [int(row[k]) for k in ["included_before_ld", "ld_excluded_markers", "included_and_excluded",
                                               "effective_partners"]] == [len(included), len(excluded), overlap, len(included)-overlap]
                for group in groups:
                    arr = handle[group][str(i)][:]
                    assert arr.dtype.kind in "iu" and arr.ndim == 1
                    assert list(arr) == (included if group == "gxg" else excluded)
                    examined += 1
        warnings = result / "WARNINGS.md"
        assert warnings.exists() == has_ld
        if warnings.exists():
            assert "3 focal marker(s)" in warnings.read_text()
        checks[name] = dict(mask_sha256=digest(hs), counts_sha256=digest(result / "focal-counts.tsv"),
                            integer_datasets_verified=examined, effective_partners=[int(r["effective_partners"]) for r in counts])
    assert checks["combined"]["effective_partners"] == checks["equivalent-ids"]["effective_partners"] == [56,56,55,60,60,55,60]
    report = dict(status="PASS", jar_sha256=digest(jar), bim_sha256=digest(bim), validator_sha256=digest(Path(__file__)),
                  h5py=h5py.__version__, hdf5=h5py.version.hdf5_version, bim_rows=len(loci), focal_variants=focal_ids,
                  mask_cases=checks, historical_ukb_rerun=False)
    (out / "qualification.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["jar", "bim", "out"]:
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    main(args.jar.resolve(), args.bim.resolve(), args.out.resolve())
