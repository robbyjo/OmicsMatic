# SPDX-License-Identifier: GPL-3.0-or-later
"""Fetch or verify pinned human Illumina Isis test controls (Python 3.11+, standard library).

The archival BAMs, hg19 and hg38 reference intervals and independent cancer
panel manifest are human comparison controls. None is an R006 study input.
The interval files contain uppercase ASCII DNA without a header or line ending.
UCSC chain file use is subject to https://genome.ucsc.edu/license/EULA.pdf.
See https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/README.txt
before fetching. Keep this notice file with the chain.
"""
import argparse
import csv
import gzip
import hashlib
import http.client
import io
import json
from pathlib import Path
import sys
import time
import urllib.error
import urllib.request
import zipfile

PISCES = "https://raw.githubusercontent.com/Illumina/Pisces/be8830fbffc15425335e42bcdb016328bf1fe484/"
SHARED = PISCES + "src/test/SharedData/Bams/"
TESTS = PISCES + "src/test/Pisces.Tests/TestData/"
ARCHIVE_MEMBER = "TruSeq_Amplicon_Cancer_Panel_Manifest_AFP1_PN15032433_B.txt"
MEMBER_BYTES = 104352
MEMBER_SHA256 = "a8f32d91a4706fdf448c1204ff93d7b125554c7b58d3ffa58b4ed5a9c454de06"
# File name -> (source URL, bytes on disk, SHA-256).
FILES = {
    "Chr17Chr19.bam": (SHARED + "Chr17Chr19.bam", 15085, "b2f4130178c76cb9daa02cd06447556e5a94748a901b6cebd1652e07694f92b3"),
    "Sample1_S1.bam": (TESTS + "Sample1_S1.bam", 8570, "2b7f4678fd4e8079ef18a0a625c59a9cd7aa8a1ed4a920ac0045bd6d69aa7228"),
    "example_S1.bam": (PISCES + "testdata/example_S1.bam", 10312937, "2048a0517af97bbd54202bc71cc15e638a99c4d9a8b367501896a421ef551d11"),
    "small_S1.bam": (SHARED + "small_S1.bam", 55923, "4c05db032bc1bbdce03675812dbdeafad9ae6ea1ed4ade3411b1c317baf4324a"),
    "edgeIns_S2.bam": (TESTS + "edgeIns_S2.bam", 6593, "2f6b79c9d94b078c14c12fc8fd17add2ec7751735f9950c5fc493eae567d57a6"),
    "edgeIndel_S2.bam": (TESTS + "edgeIndel_S2.bam", 6529, "394f85028f305e75faafc8d962aef044495f7f66a6663a4697f603d364f017c4"),
    "manifest.zip": (
        "https://support.illumina.com/content/dam/illumina-support/documents/downloads/productfiles/truseq/"
        "truseq-amplicon-cancer-panel-manifest-AFP1-15032433-b.zip",
        26421, "3330002790a5b83b7ab357d3048c4509aec65a0ea47f5cf7872053a8435cb435"),
}
# UCSC hg19 to hg38 release served with Last-Modified 2026-12-15 20:11:33 GMT.
# The official md5sum.txt also lists b98bdc3f4942e6b0f8b55fd830edc206.
CHAIN_BASE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/"
CHAIN = "hg19ToHg38.over.chain.gz"
FILES["README.txt"] = (CHAIN_BASE + "README.txt", 3673,
                       "ca64269a5cfd02c327d8a055a4ab935b083f7c7055351422f7eceb73a276d958")
FILES[CHAIN] = (CHAIN_BASE + CHAIN, 225277,
                "3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d")

# All coordinates use zero-based starts and exclusive ends on the forward strand.
# Keep the BAM controls separate from the additional reverse-strand manifest target.
INTERVALS = {
    "chr1": (115252174, 115258804),
    "chr7": (116376888, 116377032),
    "chr12": (25378539, 25398319),
    "chr14": (105246470, 105246629),
    "chr17": (7572951, 7573105),
    "chr19": (3118882, 3118984),
}
REVERSE_TARGET = "PIK3CA13_20.chr3.178952007.178952150_tile_2"
HG19_INTERVALS = {**INTERVALS, "chr3": (178951998, 178952184)}
HG38_INTERVALS = {
    "chr1": (114709553, 114716183),
    "chr7": (116736834, 116736978),
    "chr12": (25225605, 25245385),
    "chr14": (104780133, 104780292),
    "chr17": (7669633, 7669787),
    "chr19": (3118884, 3118986),
    "chr3": (179234210, 179234396),
}
CHAIN_IDS = {"chr1": 2, "chr7": 7, "chr12": 11, "chr14": 15, "chr17": 18, "chr19": 21, "chr3": 3}
# The two assembly-specific API requests returned identical DNA for each interval.
SEQUENCE_SHA256 = {
    "chr3": "7023be12a0be0fdc123ab94e9888f7d3a063f918d36236cf9d3132529d790cb0",
    "chr1": "fcd4a52d5e885c6c1ce6abc612d96c7485a1f02de36b62ebb08a9871e5227017",
    "chr7": "3768dbd396cc645e782481d50f17cfaf85a650dbaf5794f4ebdf8f27cf1d0040",
    "chr12": "d695b77e7a0c0170823dce3cd95c4dcc511245035fa9f5f451338a8ba3bd188e",
    "chr14": "c80ad4374c666ee771e510c07bcbaf8a057388a7f4fe524524f2829f06bb9e38",
    "chr17": "44d0bfbb80f17b8566e6ee79874f2af0ea0aab2b8798795fd533528e4cbd709b",
    "chr19": "33acf53c05efe9bab610d2d7ba149f56eb65f4b7a5564c648b5a657e0ca945ed",
}
SEQUENCE_REQUESTS = {}
for genome, intervals, prefix in (("hg19", HG19_INTERVALS, ""), ("hg38", HG38_INTERVALS, "hg38-")):
    for chrom, (start, end) in intervals.items():
        name = f"{prefix}{chrom}.txt"
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome={genome};chrom={chrom};start={start};end={end}"
        SEQUENCE_REQUESTS[name] = (genome, chrom, start, end)
        FILES[name] = (url, end - start, SEQUENCE_SHA256[chrom])

# Empirical fixture offsets, not genome conversions. Add to a mapped BAM position
# before subtracting its interval start. Never apply to a different input file.
# The two MET test files share the same reference shift. Their 757 NM=0
# aligned segments per BAM match this offset within the hg19 MET locus.
# In the NRAS fixture, matching consecutive 20-base chunks of mapped segments
# identifies the dominant offset. Confirm NM against these intervals separately.
OFFSETS = {
    "Chr17Chr19.bam": 0,
    "Sample1_S1.bam": 0,
    "example_S1.bam": 0,
    "small_S1.bam": 115258720,
    "edgeIns_S2.bam": 116376800,
    "edgeIndel_S2.bam": 116376800,
}


def check(data, name):
    _, size, digest = FILES[name]
    if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Incorrect size or SHA-256 for {name}")
    if name == "manifest.zip":
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            if (z.namelist() != [ARCHIVE_MEMBER] or z.getinfo(ARCHIVE_MEMBER).file_size != MEMBER_BYTES
                    or hashlib.sha256(z.read(ARCHIVE_MEMBER)).hexdigest() != MEMBER_SHA256):
                raise ValueError("Unexpected manifest archive contents")


def fetch(name):
    url, size, _ = FILES[name]
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                data = response.read(size + (8192 if name in SEQUENCE_REQUESTS else 1))
            break
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError):
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)
    if name in SEQUENCE_REQUESTS:
        response = json.loads(data)
        if not isinstance(response, dict) or not isinstance(response.get("dna"), str):
            raise ValueError(f"Missing reference DNA for {name}")
        if tuple(response.get(k) for k in ("genome", "chrom", "start", "end")) != SEQUENCE_REQUESTS[name]:
            raise ValueError(f"Incorrect assembly or interval returned for {name}")
        data = response["dna"].upper().encode("ascii")
    check(data, name)
    return data


def verify_mapping(contents):
    """Check only the seven pinned, single-block, forward-strand mappings."""
    matches = {chrom: [] for chrom in HG19_INTERVALS}
    for line in gzip.decompress(contents[CHAIN]).decode("ascii").splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "chain":
            _, _, chrom, _, strand, source, _, dest, _, orientation, target, _, chain_id = fields
            source, target = int(source), int(target)
        elif chrom in HG19_INTERVALS:
            size = int(fields[0])
            start, end = HG19_INTERVALS[chrom]
            if source <= start < end <= source + size:
                delta = target - source
                matches[chrom].append((int(chain_id), strand, dest, orientation, start + delta, end + delta))
            if len(fields) == 3:
                source += size + int(fields[1])
                target += size + int(fields[2])
    for chrom, interval in HG38_INTERVALS.items():
        if matches[chrom] != [(CHAIN_IDS[chrom], "+", chrom, "+", *interval)]:
            raise ValueError(f"Expected a single matching ungapped forward block for {chrom}")
        if contents[f"{chrom}.txt"] != contents[f"hg38-{chrom}.txt"]:
            raise ValueError(f"Reference bases differ between the two assemblies for {chrom}")

    # In this target the probe row is '+' and the target row is '-'.
    # Only the target's inner 129 bases require reverse complementation.
    with zipfile.ZipFile(io.BytesIO(contents["manifest.zip"])) as archive:
        lines = archive.read(ARCHIVE_MEMBER).decode("utf-8-sig").splitlines()
    probes = next(i for i, row in enumerate(lines) if row.startswith("[Probes]"))
    targets = next(i for i, row in enumerate(lines) if row.startswith("[Targets]"))
    probe, = (r for r in csv.DictReader(lines[probes + 1:targets], delimiter="\t")
              if r["Target ID"] == REVERSE_TARGET)
    target, = (r for r in csv.DictReader(lines[targets + 1:], delimiter="\t")
               if r["TargetA"] == r["TargetB"] == REVERSE_TARGET and r["Target Number"] == "1")
    bounds = (int(target["Start Position"]) - 1, int(target["End Position"]))
    if (target["Build ID"] != "hg19" or target["Chromosome"] != "chr3" or bounds != HG19_INTERVALS["chr3"]
            or target["Probe Strand"] != "-" or probe["Probe Strand"] != "+"):
        raise ValueError("Unexpected PIK3CA manifest coordinates or strand")
    inner = target["Sequence"].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    forward = probe["ULSO Sequence"] + inner + probe["DLSO Sequence"]
    if forward.encode("ascii") != contents["chr3.txt"]:
        raise ValueError("PIK3CA reverse target does not match the independent forward reference")


def verify(folder):
    contents = {}
    for name, (_, size, _) in FILES.items():
        file = folder / name
        if not file.is_file():
            raise FileNotFoundError(f"Missing {name}")
        if file.stat().st_size != size:
            raise ValueError(f"Incorrect size for {name}")
        contents[name] = file.read_bytes()
        check(contents[name], name)
    verify_mapping(contents)


def download(folder):
    if folder.exists() or folder.is_symlink() or not folder.parent.is_dir():
        raise ValueError("Choose a new directory in an existing writable parent")
    # Verify all remote contents before creating any output.
    contents = {name: fetch(name) for name in FILES}
    verify_mapping(contents)
    folder.mkdir()
    for name, data in contents.items():
        with (folder / name).open("xb") as out:
            out.write(data)
    verify(folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path, help="Fetch into a new directory")
    group.add_argument("--verify", type=Path, help="Check existing files without network access")
    args = parser.parse_args()
    try:
        if args.verify is not None:
            verify(args.verify)
        else:
            download(args.out)
    except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError, FileNotFoundError) as error:
        print("SKIP3.", error, "Restore access to the pinned sources or provide all verified controls.",
              "Skip the comparison until then.", file=sys.stderr)
        return 3
    except (OSError, ValueError, zipfile.BadZipFile) as error:
        print("FAIL2.", error, "Check permissions, space, source revision and file integrity.",
              "Discard incomplete outputs and retry in a fresh directory.", file=sys.stderr)
        return 2
    print(f"PASS. Verified {len(FILES)} files, 7 identical hg19/hg38 intervals and the reverse PIK3CA target.")
    print("WARNING. The manifest is a separate control. The archived BAMs do not establish",
          "the R006 study inputs, alignment parameters or hg38 results.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
