"""Compare release coverage reference files and normal souporcell count with original VarTrix."""
import argparse
import hashlib
import json
import subprocess
import tarfile
from pathlib import Path

SOURCE_SHA = "2ccb5dfdf3b0ee0cb149d181229177fa29b7820f5b77c772014ca32d53df5523"
COMMIT = "7f640f2ab390c3cc85cba8f421db7f0759625341"
BINARY_SHA = "a1e4f5e1dc5937d0b09bfcdcac3970d76a13f9e6beac5fdf10c78f1d6e517417"
FILES = ["test.bam", "test.bam.bai", "test.fa", "test.fa.fai", "test.vcf", "barcodes.tsv",
         "test_coverage.mtx", "test_coverage_umi.mtx", "test_coverage_ref.mtx", "test_coverage_ref_umi.mtx"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def matrix(path):
    lines = path.read_text().splitlines()
    if lines[0].lower() != "%%matrixmarket matrix coordinate real general":
        raise ValueError(f"Unexpected VarTrix output matrix type: {path}")
    values = [tuple(map(int, line.split())) for line in lines[1:] if line and not line.startswith("%")]
    nrow, ncol, entries = values[0]
    coords = {(r, c): v for r, c, v in values[1:]}
    if len(coords) != entries or len(values) != entries + 1:
        raise ValueError("Entry count mismatch")
    return (nrow, ncol, entries), coords


def run(args, log):
    with log.open("xb") as f:
        subprocess.run(args, stdout=f, stderr=f, check=True)


def compare(archive, executable, jar, root):
    root.mkdir()
    if sha(archive) != SOURCE_SHA or sha(executable) != BINARY_SHA:
        raise ValueError("Release archive or Linux executable differs from pinned source")
    src = root / "originals"
    src.mkdir()
    with tarfile.open(archive) as t:
        for name in FILES:
            item = t.getmember("vartrix-1.1.22/test/" + name)
            if not item.isfile():
                raise ValueError("Expected regular test member")
            (src / name).write_bytes(t.extractfile(item).read())
    results = {}
    for label, mapq, umi in [("mapq30_umi", 30, True), ("mapq0_umi", 0, True), ("mapq0_reads", 0, False)]:
        direct = root / ("direct-" + label)
        direct.mkdir()
        cmd = [executable, "--bam", src / "test.bam", "--vcf", src / "test.vcf", "--cell-barcodes", src / "barcodes.tsv",
               "--fasta", src / "test.fa", "--mapq", str(mapq), "--threads", "1", "--scoring-method", "coverage",
               "--out-matrix", direct / "alt.mtx", "--ref-matrix", direct / "ref.mtx",
               "--out-variants", direct / "variants.tsv", "--out-barcodes", direct / "barcodes.tsv"]
        if umi:
            cmd.append("--umi")
        run(cmd, direct / "direct.log")
        out = root / ("packaged-" + label)
        cmd = ["java", "-jar", jar, "souporcell", "count", "--bam", src / "test.bam", "--vcf", src / "test.vcf",
               "--fasta", src / "test.fa", "--barcodes", src / "barcodes.tsv", "--out", out, "--executable", executable]
        if mapq != 30:
            cmd += ["--mapq", str(mapq), "--umi", str(umi).lower()]
        run(cmd, root / (label + ".log"))
        names = ("ref.mtx", "alt.mtx", "variants.tsv", "barcodes.tsv")
        if not all((out / "results" / n).read_bytes() == (direct / n).read_bytes() for n in names):
            raise ValueError(f"Packaged/direct output differs for {label}")
        dims, ref = matrix(direct / "ref.mtx")
        other_dims, alt = matrix(direct / "alt.mtx")
        if dims != other_dims or list(ref) != list(alt):
            raise ValueError("Paired outputs lost coordinate alignment")
        expected = None
        if mapq == 0:
            suffix = "_umi" if umi else ""
            expected = all(matrix(src / ("test_coverage" + extra + suffix + ".mtx")) == matrix(direct / name)
                           for extra, name in [("", "alt.mtx"), ("_ref", "ref.mtx")])
            if not expected:
                raise ValueError("Public release test expectations differ")
        results[label] = {"data_loci": dims[0], "barcodes": dims[1], "paired_entries": dims[2],
                          "matched_files": len(names), "all_outputs_byte_identical_to_original": True,
                          "expected_official_matrices_match": expected,
                          "summed_ref_coverage": sum(ref.values()), "summed_alt_coverage": sum(alt.values())}
    # This distinct whitelist exercises an original valid empty observation matrix.
    absent = root / "nonoverlapping.tsv"
    absent.write_text("AAAAAAAAAAAAAAAA-99\n")
    empty = root / "zero-coverage"
    direct_empty = root / "direct-zero-coverage"
    direct_empty.mkdir()
    run([executable, "--bam", src / "test.bam", "--vcf", src / "test.vcf", "--fasta", src / "test.fa",
         "--cell-barcodes", absent, "--mapq", "30", "--threads", "1", "--scoring-method", "coverage", "--umi",
         "--ref-matrix", direct_empty / "ref.mtx", "--out-matrix", direct_empty / "alt.mtx"], direct_empty / "log")
    run(["java", "-jar", jar, "souporcell", "count", "--bam", src / "test.bam", "--vcf", src / "test.vcf",
         "--fasta", src / "test.fa", "--barcodes", absent, "--out", empty, "--executable", executable],
        root / "zero-coverage.log")
    if any(matrix(empty / "results" / n) != ((4, 1, 0), {}) or
           (empty / "results" / n).read_bytes() != (direct_empty / n).read_bytes() for n in ["ref.mtx", "alt.mtx"]):
        raise ValueError("Expected complete zero-coverage matrices")
    warning = (empty / "WARNINGS.md").read_text()
    if "No reference or alternate coverage" not in warning or "CB/UB" not in warning:
        raise ValueError("Missing actionable zero-coverage warning")
    return {"jar_sha256": sha(jar), "vartrix_sha256": BINARY_SHA, "source_archive_sha256": SOURCE_SHA,
            "source_commit": COMMIT, "cases": results, "inputs": {n: sha(src / n) for n in FILES},
            "default_settings": {"mapq": 30, "umi": True, "scoring_method": "coverage", "threads": 1},
            "zero_coverage_control": {"original_dimensions": [4, 1, 0], "retained_both_empty_matrices": True,
                                      "actionable_CB_UB_warning": True},
            "scope": "Original released four-chromosome-segment RNA test; supplied variant coverage counting."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["source_archive", "executable", "jar", "new_scratch"]:
        p.add_argument(key, type=lambda x: Path(x).resolve())
    args = p.parse_args()
    print(json.dumps(compare(args.source_archive, args.executable, args.jar, args.new_scratch), indent=2))
