"""Generate the synthetic hg38-coordinate test and refresh the pinned upstream comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def fixture(root):
    barcodes = root / "barcodes.tsv"
    barcodes.write_bytes(b"C-1\nA-1\nB-1\n")
    vcf = root / "sites.vcf"
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>",
             "##contig=<ID=chr2,length=242193529>", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for chrom, pos, ref, alt in [(1, 101, "A", "C"), (1, 120, "C", "T"), (1, 190, "G", "T"),
                                 (1, 400, "T", "A"), (2, 101, "T", "G")]:
        lines.append(f"chr{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.")
    vcf.write_bytes(("\n".join(lines) + "\n").encode())
    sam = root / "aligned.sam"
    rows = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:248956422", "@SQ\tSN:chr2\tLN:242193529"]

    def emit(cell, umi, bases, flag=0, mq=60, cigar="40M", pos=100, chrom=1):
        fields = [f"r{len(rows)}", flag, f"chr{chrom}", pos, mq, cigar, "*", 0, 0,
                  bases, "!" * len(bases)]
        if cell:
            fields.append("CB:Z:" + cell + "-1")
        if umi:
            fields.extend(["UR:Z:" + umi, "UB:Z:shared"])
        rows.append("\t".join(map(str, fields)))

    for i in range(18):
        emit("A", f"u{i}", "A" * 40 if i % 2 else "C" * 40)
    emit("A", "u0", "A" * 40)
    emit("B", "u0", "C" * 40, mq=20)
    emit("B", "u1", "T" * 30, cigar="30M")
    emit("A", "u18", "N" * 40, flag=1024)
    emit("A", "u19", "A" * 40, flag=2048)
    emit("A", "u20", "TT" + "C" * 38, cigar="2S38M")
    emit("A", "u21", "A" * 20 + "G" * 20, cigar="10M1I29M")
    emit("A", "u22", "T" * 39, cigar="1M1D38M")
    emit("B", "u23", "A" * 38, cigar="19M2N19M")
    emit("X", "u24", "C" * 40)
    emit(None, "u25", "C" * 40)
    emit("B", None, "C" * 40)
    emit("A", "u26", "C" * 40, mq=19)
    emit("B", "u27", "C" * 30, cigar="29M1S")
    for flag in [256, 512, 73]:
        emit("B", f"x{flag}", "C" * 40, flag=flag)
    emit("A", "u0", "A" * 40, pos=189)
    emit("A", "u0", "G" * 40, chrom=2)
    emit("B", "u0", "T" * 40, chrom=2)
    sam.write_bytes(("\n".join(rows) + "\n").encode())
    return sam, vcf, barcodes


def collect(folder):
    results = {}
    for column in ["AD", "DP", "OTH"]:
        lines = (folder / f"cellSNP.tag.{column}.mtx").read_text().splitlines()
        results[column] = [[int(x) for x in line.split()] for line in lines if not line.startswith("%")]
    results["cells"] = (folder / "cellSNP.samples.tsv").read_text().splitlines()
    vcf = folder / "cellSNP.base.vcf"
    lines = vcf.read_text() if vcf.exists() else gzip.decompress((folder / "cellSNP.base.vcf.gz").read_bytes()).decode()
    results["sites"] = [x for x in lines.splitlines() if not x.startswith("#")]
    return results


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ["work", "receipt", "cellsnp", "samtools"]:
        ap.add_argument("--" + name, required=True, type=Path)
    args = ap.parse_args()
    if digest(args.cellsnp) != "2bdde2d2d5cb50a5a4419597052064c8be81dda44c8a604b0e1f6d20dc36da36":
        raise RuntimeError("Expected Bioconda cellsnp-lite 1.2.2 hb0d9459_3")
    args.work.mkdir()
    sam, vcf, barcodes = fixture(args.work)
    bam = args.work / "aligned.bam"
    subprocess.run([args.samtools, "view", "--no-PG", "-b", "-o", bam, sam], check=True)
    subprocess.run([args.samtools, "index", bam], check=True)
    result = {"fixture_sha256": [digest(f) for f in [sam, vcf, barcodes]], "reference_sha256": digest(Path(__file__)),
              "cellsnp_sha256": digest(args.cellsnp), "bam_sha256": digest(bam), "cases": {}}
    for label, flags in [("default", []), ("all", ["--minCOUNT", "1"]),
                         ("inclusive", ["--minCOUNT", "25"]), ("empty", ["--minCOUNT", "26"]),
                         ("corrected", ["--minCOUNT", "1", "--UMItag", "UB"])]:
        out = args.work / label
        subprocess.run([args.cellsnp, "-s", bam, "-R", vcf, "-b", barcodes, "-O", out, *flags], check=True)
        result["cases"][label] = collect(out)
    with args.receipt.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
