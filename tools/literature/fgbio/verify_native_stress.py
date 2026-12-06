"""Compare P137 native fgbio adjacency with the pinned original after an external sort spill."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def generate(path):
    rng = random.Random(137130)
    reads = []
    # Many distinct same-position UMIs force Scala's successive hash-table resizes.
    # Parents of the same abundance compete for shared, lower-frequency neighbours.
    for locus in range(55):
        umis = ["".join(rng.choices("ACGT", k=7)) for _ in range(100)]
        umis.extend(["AAAAAAA", "AAAAAAC", "AAAAACC", "CAAAAAA", "CCAAAAA"])
        for i, umi in enumerate(umis):
            copies = 7 if i % 5 == 0 else (3 if i % 3 == 0 else 1)
            for _ in range(copies):
                reads.append((100 + locus * 40, umi, "r"))
    # Unique later loci add enough accepted records to trigger the Java external sort;
    # include a short clipped alignment and a second library to exercise the grouping key.
    while len(reads) < 102347:
        i = len(reads)
        reads.append((5000 + ((i // 6) * 4), ("ACGTACC","ACGTACG","ACGTATG")[i % 3], "s" if i % 11 == 0 else "r"))
    order = list(range(len(reads)))
    rng.shuffle(order)
    with path.open("w", encoding="ascii", newline="\n") as dest:
        dest.write("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000000\n"
                   "@RG\tID:r\tSM:control\tLB:one\n@RG\tID:s\tSM:control\tLB:two\n")
        for i in order:
            pos, umi, rg = reads[i]
            cigar = "2S8M" if i % 13 == 0 else "10M"
            flag = 16 if i % 31 == 0 else 0
            dest.write(f"r{i:06d}\t{flag}\tchr1\t{pos}\t60\t{cigar}\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:{rg}\tRX:Z:{umi}\n")
    return len(reads)


def run(command, log):
    with log.open("wb") as output:
        subprocess.run(list(map(str,command)),stdout=output,stderr=subprocess.STDOUT,check=True)


def alignment_digest(bam):
    digest = hashlib.sha256()
    count = 0
    with subprocess.Popen(["samtools","view",str(bam)],stdout=subprocess.PIPE) as process:
        for line in process.stdout:
            fields = line.rstrip(b"\n").split(b"\t")
            # SAM permits arbitrary tag order. Compare the full ordered records with all typed tags.
            if not any(tag.startswith(b"MI:Z:") for tag in fields[11:]):
                raise ValueError("Missing molecular ID")
            digest.update(b"\t".join(fields[:11]+sorted(fields[11:]))+b"\n")
            count += 1
        if process.wait() != 0:
            raise ValueError("samtools could not decode the complete BAM")
    return count, digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("native","upstream","work","receipt"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if sha256(args.upstream) != "f35f0287848516d6ac40eb248cccba9fc39c516aa1cfa05e71a86e67bb3dfd42":
        raise ValueError("Use the original 1.3.0 release JAR")
    args.work.mkdir()
    sam = args.work/"input.sam"
    n = generate(sam)
    up_bam, up_hist = args.work/"upstream.bam", args.work/"upstream.txt"
    run(["java","-Xmx1g","-jar",args.upstream,"--tmp-dir",args.work,"GroupReadsByUmi",
         "-i",sam,"-o",up_bam,"-s","adjacency","-e","1","-m","30","-f",up_hist],args.work/"upstream.log")
    dest = args.work/"native"
    run(["java","-Xmx1g","-jar",args.native,"fgbio","group-native","--input",sam,"--out",dest],args.work/"native.log")
    up, nat = alignment_digest(up_bam), alignment_digest(dest/"output.bam")
    if up != nat or up[0] != n or up_hist.read_bytes() != (dest/"family-size-histogram.txt").read_bytes():
        raise ValueError(f"Complete ordered record or histogram comparison failed: expected {n}, original {up}, native {nat}")
    report = dict(status="PASS",scope="Seeded software regression, external sorting and competing UMI roots",
                  seed=137130, input_sha256=sha256(sam), records_compared=n, min_map_q=30, edits=1,
                  native_jar_sha256=sha256(args.native), fgbio_jar_sha256=sha256(args.upstream),
                  ordered_alignment_sha256=up[1], histogram_sha256=sha256(up_hist),
                  metrics_rows=len(up_hist.read_text().splitlines())-1,
                  comparator="Every required SAM field and optional typed tag, exact BAM order; byte-identical original histogram")
    with args.receipt.open("x",encoding="utf-8") as output:
        json.dump(report,output,indent=2);output.write("\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
