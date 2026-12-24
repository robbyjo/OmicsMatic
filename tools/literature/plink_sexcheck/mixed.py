# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare a private, mixed-sex 1000 Genomes control from GENESIS 2.42.0."""
from collections import Counter
import gzip
from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path
import re
import subprocess
import tarfile
from tempfile import TemporaryDirectory


SOURCE = "https://bioconductor.org/packages/3.23/bioc/src/contrib/GENESIS_2.42.0.tar.gz"
ARCHIVE_SHA256 = "c0c9189cba853f1a7483f6847ace3b8f5efd806b40c0a4cdf88fba3de640a3eb"
VCF = "GENESIS/inst/extdata/1KG/1KG_phase3_subset_chrX.vcf.gz"
ANNOTATION = "GENESIS/data/sample_annotation_1KG.rda"
MEMBERS = {
    VCF: "8298570caa3a263d58ad6f3bae90479dd7d31ad70fc479f549d62757e6a1dfd5",
    ANNOTATION: "7bf5de0cb5fed5abdb171a6dad6eec4554057c1af0c1bf71be0d55af7bcd8551",
}

READ_LABELS = r"""
env <- new.env(parent = emptyenv())
stopifnot(identical(load("annotation.rda", envir = env), "sample_annotation_1KG"))
x <- env$sample_annotation_1KG
stopifnot(is.data.frame(x), identical(names(x), c("sample.id", "Population", "sex")),
          nrow(x) == 100L, !anyNA(x), !anyDuplicated(x$sample.id), all(x$sex %in% c("M", "F")))
cat(paste(x$sample.id, as.character(x$sex), sep = "\t"), sep = "\n")
"""


def require(ok, message):
    if not ok:
        raise ValueError(message)


def members(archive):
    require(archive.stat().st_size == 3998946, "Unexpected GENESIS archive size")
    raw = archive.read_bytes()
    require(sha256(raw).hexdigest() == ARCHIVE_SHA256, "Check GENESIS archive SHA-256")
    files = {}
    with tarfile.open(fileobj=BytesIO(raw), mode="r:gz") as bundle:
        for name, expected in MEMBERS.items():
            entry = bundle.getmember(name)
            require(entry.isfile(), "Expected a regular GENESIS member")
            files[name] = bundle.extractfile(entry).read()
            require(sha256(files[name]).hexdigest() == expected, "Check GENESIS member SHA-256")
    return files


def run(cmd, folder):
    env = dict(os.environ, TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder))
    result = subprocess.run(cmd, cwd=folder, env=env, capture_output=True, timeout=120)
    # Program logs may contain identifiers. Do not forward them into public summaries.
    if result.returncode:
        raise RuntimeError(f"Check {Path(cmd[0]).name} and its options. Exit code {result.returncode}")
    return result.stdout.decode("ascii")


def build_vcf(files, rscript, folder):
    (folder / "annotation.rda").write_bytes(files[ANNOTATION])
    (folder / "labels.R").write_text(READ_LABELS, encoding="ascii")
    lines = run([rscript, "--vanilla", "labels.R"], folder).splitlines()
    labels = [line.split("\t") for line in lines]
    require(len(labels) == 100 and all(len(row) == 2 for row in labels), "Check 1KG annotation")
    ids = [sample for sample, sex in labels]
    require(len(set(ids)) == 100 and all(re.fullmatch(r"(HG|NA)\d+", s) for s in ids),
            "Invalid or duplicated 1KG identifier")
    require(Counter(sex for sample, sex in labels) == {"M": 53, "F": 47}, "Check 1KG sex codes")
    fam = [[s, s, "0", "0", "1" if sex == "M" else "2", "-9"] for s, sex in labels]
    (folder / "sex.tsv").write_bytes("".join(f"{r[0]}\t{r[1]}\t{r[4]}\n" for r in fam).encode())
    text = gzip.decompress(files[VCF]).decode("ascii")
    require("hs37d5.fa.gz" in text, "Expected GRCh37 / hs37d5 reference")
    rows = [line.split("\t") for line in text.splitlines() if not line.startswith("##")]
    header = rows[0]
    require(header[:9] == "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()
            and header[9:] == ids and len(rows) == 1121, "Check 1KG VCF sample order and row count")

    bim = []
    bed = bytearray(b"\x6c\x1b\x01")
    # Expected PLINK BED states for A1=ALT, A2=REF. Preserve half calls in the VCF
    # and explicitly request haploid handling in PLINK, then verify every packed byte.
    codes = {"M": {"0/.": 3, "1/.": 0}, "F": {"0|0": 3, "0|1": 2, "1|0": 2, "1|1": 0}}
    with (folder / "panel.vcf").open("w", encoding="ascii", newline="\n") as out:
        out.write('##fileformat=VCFv4.2\n##contig=<ID=X>\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("\t".join(header) + "\n")
        last = 0
        for row in rows[1:]:
            require(len(row) == len(header) and row[0] == "X" and row[8] == "GT", "Check X VCF fields")
            pos = int(row[1])
            # GRCh37 non-PAR interval, one-based and inclusive.
            if not 2699521 <= pos <= 154931043 or row[6] != "PASS":
                continue
            ref, alt = row[3:5]
            if not all(base in {"A", "C", "G", "T"} for base in (ref, alt)):
                continue
            require(pos > last and ref != alt, "Check X positions and alleles")
            last = pos
            marker = f"X:{pos}:{ref}:{alt}"
            bim.append(["23", marker, "0", str(pos), alt, ref])
            row[2], row[5], row[7] = marker, ".", "."
            out.write("\t".join(row) + "\n")
            packed = bytearray(25)
            for i, ((sample, sex), call) in enumerate(zip(labels, row[9:], strict=True)):
                require(call in codes[sex], "Unexpected genotype or ploidy in 1KG X control")
                packed[i // 4] |= codes[sex][call] << (2 * (i % 4))
            bed.extend(packed)
    require(len(bim) == 950 and bim[0][3] == "2878557" and last == 154793903,
            "Unexpected 1KG non-PAR marker selection")
    return fam, bim, bed


def prepare(archive: Path, rscript: Path, plink: Path, dest: Path):
    """Use the pinned source tarball, base R and PLINK 1.9. Keep the output trio private."""
    files = members(archive)
    dest = dest.resolve()
    dest.mkdir(mode=0o700)
    with TemporaryDirectory(dir=dest) as scratch:
        folder = Path(scratch)
        fam, bim, bed = build_vcf(files, rscript.resolve(), folder)
        exe = plink.resolve()
        version = run([exe, "--version"], folder).strip().splitlines()[0]
        require(version.startswith("PLINK v1.9"), "Supply PLINK 1.9")
        run([exe, "--vcf", "panel.vcf", "--vcf-half-call", "haploid", "--double-id",
             "--update-sex", "sex.tsv", "--keep-allele-order", "--threads", "1",
             "--make-bed", "--out", "cohort"], folder)
        for suffix, expected in (("fam", fam), ("bim", bim)):
            rows = (folder / ("cohort." + suffix)).read_text(encoding="ascii").splitlines()
            require([line.split() for line in rows] == expected, "Check PLINK " + suffix + " fields and order")
        require((folder / "cohort.bed").read_bytes() == bed, "Converted BED differs from 1KG genotype calls")
        outputs = {}
        for suffix in ("bed", "bim", "fam"):
            name = "cohort." + suffix
            content = (folder / name).read_bytes()
            outputs[name] = sha256(content).hexdigest()
            (dest / name).write_bytes(content)
    return dict(source=SOURCE, archive_sha256=ARCHIVE_SHA256, member_sha256=MEMBERS,
                plink_version=version, samples=100, male=53, female=47, source_markers=1120,
                markers=950, reference="GRCh37", half_calls_as_haploid=53*950,
                verified_calls=100*950, output_sha256=outputs)
