"""Independently compare native END-seq strand tracks with BAMscale 0.0.9 and the P011 BEDTools workflow."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import pyBigWig


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(argv, *, output=None):
    with (output or Path(os.devnull)).open("wb") as f:
        subprocess.run(list(map(str, argv)), stdout=f, stderr=subprocess.PIPE, check=True)


def fixture(directory):
    names = {"chrControl": 1503, "chrAux": 503, "chrM": 150}
    lines = ["@HD\tVN:1.6\tSO:coordinate", *[f"@SQ\tSN:{k}\tLN:{v}" for k, v in names.items()]]
    rows = [
        ("origin", 0, "chrControl", 1, 60, "2M", 2),
        ("rev", 16, "chrControl", 34, 60, "5M3D7M", 12),
        ("fwd", 0, "chrControl", 38, 60, "4M2N4M", 8),
        ("nested", 0, "chrControl", 39, 60, "4M", 4),
        ("pad", 16, "chrControl", 41, 60, "2M2P4M", 6),
        ("dup", 1024, "chrControl", 43, 60, "3M", 3),
        ("secondary", 256, "chrControl", 44, 60, "5M", 5),
        ("supplementary", 2048, "chrControl", 46, 60, "8M", 8),
        ("qc", 512, "chrControl", 65, 60, "4M", 4),
        ("lowmapq", 0, "chrControl", 75, 2, "6M", 6),
        ("extended", 0, "chrControl", 80, 60, "3=2X4M", 9),
        ("clipped", 16, "chrControl", 340, 60, "2S8M2I2M", 14),
        ("blacklisted", 0, "chrControl", 501, 60, "11M", 11),
        ("prefix-random-read", 0, "chrControl", 528, 60, "10M", 10),
        ("forwardLast", 0, "chrControl", 1490, 60, "11M", 11),
        ("reverseLast", 16, "chrControl", 1499, 60, "5M", 5),
        ("other", 0, "chrAux", 5, 60, "10M", 10),
        ("mt", 16, "chrM", 10, 60, "10M", 10),
    ]
    for name, flag, chrom, pos, mapq, cigar, n in rows:
        lines.append(f"{name}\t{flag}\t{chrom}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t" + "A"*n + "\t" + "I"*n)
    sam = directory / "designed.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = directory / "designed.bam"
    run(["samtools", "view", "-b", "-o", bam, sam])
    run(["samtools", "index", bam])
    (directory / "mask.bed").write_text("chrControl\t502\t504\n")
    return bam


def dictionary(bam):
    header = subprocess.check_output(["samtools", "view", "-H", str(bam)], text=True)
    result = {}
    for line in header.splitlines():
        if line.startswith("@SQ\t"):
            fields = dict(x.split(":", 1) for x in line.split("\t")[1:])
            result[fields["SN"]] = int(fields["LN"])
    return result


def author(directory, bam, chroms, mask):
    sizes = directory / "chrom.sizes"
    sizes.write_text("".join(f"{key}\t{value}\n" for key, value in chroms.items()))
    filt = directory / "mapq.bam"
    pre = directory / "initial.bed"
    run(["samtools", "view", "-bq", 3, "-o", filt, bam])
    run(["bedtools", "bamtobed", "-i", filt], output=pre)
    if mask:
        masked = directory / "unmasked.bed"
        run(["bedtools", "intersect", "-v", "-a", pre, "-b", mask], output=masked)
        pre = masked
    bed = directory / "retained.bed"
    lines = [l for l in pre.read_text().splitlines() if not any(t in l for t in ("hap","random","chrUn","chrM"))]
    bed.write_text("".join(l+"\n" for l in lines))
    denom = len(lines)
    if not denom:
        raise AssertionError("Designed and measured author controls must contain retained reads")
    source_factor = subprocess.check_output(["bc", "-l"], input="1 / %.6f\n" % (denom/1e6), text=True).strip()
    for strand, sign in [("positive","+"), ("negative","-")]:
        run(["bedtools", "genomecov", "-bg", "-scale", source_factor, "-strand", sign,
             "-i", bed, "-g", sizes], output=directory/(strand+".bedGraph"))
    return denom


def original(directory, bam, bin_size, engine):
    count = int(subprocess.check_output(["samtools", "view", "-c", "-F", "3844", str(bam)], text=True))
    factor = 1e6 / count
    run([engine, "scale", "--operation", "endseq", "--libtype", "single", "--mapq", "0",
         "--bam", bam, "--binsize", bin_size, "--scale", "custom", "--factor", str(factor),
         "--outdir", directory, "--threads", 1], output=directory/"original.log")
    return count


def array(path, chrom, length):
    with pyBigWig.open(str(path)) as f:
        assert f.chroms()[chrom] == length
        a = np.asarray(f.values(chrom, 0, length, numpy=True), dtype="float32")
        return a if a.size else np.full(length, np.nan, dtype="float32")


def expected_bedgraph(path, chrom, length):
    values = np.full(length, np.nan, dtype="float32")
    for line in path.read_text().splitlines():
        c, a, b, d = line.split("\t")
        if c == chrom:
            values[int(a):int(b)] = np.float32(d)
    return values


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bamscale", required=True, type=Path)
    p.add_argument("--human-bam", required=True, type=Path,
                   help="original control's single-end ENCODE GM12878 650kb chr1 BAM")
    p.add_argument("--out", required=True, type=Path, help="new directory")
    p.add_argument("--jar", type=Path, help="verify this packaged command; omit to prepare independent references")
    p.add_argument("--baseline", type=Path, help="use completed standalone baseline with --jar")
    a = p.parse_args()
    dest = a.out.resolve()
    dest.mkdir()
    if bool(a.jar) != bool(a.baseline):
        p.error("Supply --jar and --baseline together")
    baseline = a.baseline.resolve() if a.baseline else dest
    designed = baseline/"designed.bam" if a.jar else fixture(baseline)
    cases = {}
    panels = [("designed", designed), ("gm12878", a.human_bam.resolve())]
    for label, bam in panels:
        chroms = dictionary(bam)
        ref = next(iter(chroms))
        mask = baseline/"mask.bed" if label == "designed" else None
        for mode, bin_size in [("author", 1), ("bamscale", 1), ("bamscale", 20)]:
            name = f"{label}-{mode}-{bin_size}"
            source = baseline / name
            if not a.jar:
                source.mkdir()
                denom = author(source,bam,chroms,mask) if mode == "author" else original(source,bam,bin_size,a.bamscale)
                (source/"denominator").write_text(str(denom))
                continue
            denom = int((source/"denominator").read_text())
            for region in [False, True]:
                key = name+("-region" if region else "-whole")
                out = dest/key
                opts = ["--blacklist", mask] if mask and mode=="author" else []
                left,right = (22,530) if label=="designed" else (15_000,145_000)
                if region:
                    opts.extend(["--region", f"{ref}:{left}-{right}"])
                run(["java", "-jar", a.jar.resolve(), "bamscale", "endseq", "--bam", bam, "--out", out,
                     "--mode",mode,"--binsize", bin_size,*opts],output=dest/(key+".log"))
                summary = dict(line.split("\t") for line in (out/"summary.tsv").read_text().splitlines()[1:])
                assert int(summary["retained"])==denom, (key,summary,denom)
                results = {}
                for strand in ["positive","negative"]:
                    present = missing = zeros = 0
                    for chrom,length in chroms.items():
                        if mode=="author":
                            expected = expected_bedgraph(source/(strand+".bedGraph"),chrom,length)
                        else:
                            expected = array(source/(bam.name+"."+strand+".endseq.bw"),chrom,length)
                        if region:
                            if chrom!=ref: expected[:]=np.nan
                            else:
                                expected[:left]=np.nan
                                expected[right:]=np.nan
                        observed=array(out/(strand+".bw"),chrom,length)
                        equal=(np.isnan(expected)&np.isnan(observed))|(expected==observed)
                        if not np.all(equal):
                            i=int(np.flatnonzero(~equal)[0])
                            raise AssertionError((key,strand,chrom,i,float(expected[i]),float(observed[i]),
                                                  int(np.count_nonzero(~equal))))
                        present+=int(np.isfinite(expected).sum())
                        missing+=int(np.isnan(expected).sum())
                        zeros+=int((expected==0).sum())
                    results[strand]={"observed_bases":present,"missing_bases":missing,"explicit_zero_bases":zeros,
                                     "all_float32_values_and_missingness_exact":True}
                cases[key]={"mode":mode,"binsize":bin_size,"whole_library_denominator":denom,"tracks":results}
                print(key,denom,"PASS",flush=True)
    if a.jar:
        report={"status":"PASS","jar_sha256":digest(a.jar),"bamscale_release":"0.0.9",
                "bamscale_commit":"faf0bf4af6804f2332c7c1fc58a291faa383bfc8","original_binary_sha256":digest(a.bamscale),
                "bedtools":subprocess.check_output(["bedtools","--version"],text=True).strip(),
                "author_pipeline_commit":"11d67b12d0700c3a367454540d3570cc4bf15bcd","pyBigWig":pyBigWig.__version__,
                "inputs":{label:digest(bam) for label,bam in panels},"cases":cases,
                "comparison":"Every float32 base value and missing-position indicator in positive and negative BigWigs. No numerical tolerance."}
        (dest/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
