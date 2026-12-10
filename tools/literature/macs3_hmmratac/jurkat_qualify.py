"""Reconstruct the P023 Jurkat duplicate filter and peak calls on both public technical runs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def describe_fragments(path):
    # Upstream chromosome order can depend on hash iteration; preserve every within-chromosome row.
    finished = {}
    chrom = None
    count = 0
    with path.open("rb") as file:
        for line in file:
            fields = line.rstrip().split(b"\t")
            if len(fields) != 3:
                raise ValueError("Expected a three-column fragment")
            name = fields[0].decode()
            if name != chrom:
                if chrom is not None:
                    finished[chrom] = [count, acc.hexdigest()]
                if name in finished:
                    raise ValueError("Chromosome reappeared: "+name)
                chrom, count, acc = name, 0, hashlib.sha256()
                previous = (-1,-1)
            coord = (int(fields[1]),int(fields[2]))
            if coord < previous:
                raise ValueError("Expected sorted fragments within chromosome "+name)
            acc.update(line)
            count += 1
            previous = coord
    if chrom is None:
        raise ValueError("Empty fragment file")
    finished[chrom] = [count, acc.hexdigest()]
    return dict(sorted(finished.items()))


def run(command, log):
    with log.open("xb") as file:
        subprocess.run(command, stderr=subprocess.STDOUT, stdout=file, check=True,
                       env={**os.environ, "OMP_NUM_THREADS":"1", "OPENBLAS_NUM_THREADS":"1",
                            "MKL_NUM_THREADS":"1", "PYTHONHASHSEED":"0"})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["filter","direct","package","verify"])
    for field in ("root","jar","macs3"):
        parser.add_argument("--"+field,type=Path,required=True)
    a = parser.parse_args()
    root = a.root.resolve()
    work = root/"whole-jurkat"
    work.mkdir(exist_ok=True)
    bams = [root/"lanes"/s/"mapped.bam" for s in ["SRR12368304","SRR12368305"]]
    fragments = work/"direct-filter"/"fragments.bedpe"
    java = ["java","-Xmx4g","-jar",a.jar,"macs3"]
    peak_flags = ["--input",fragments,"--format","BEDPE","--name","run","--save-states"]
    if a.step == "filter":
        for bam in bams:
            status = json.loads((bam.parent/"align.json").read_bytes())
            if status["status"]!="PASS" or digest(bam)!=status["bam_sha256"]:
                raise ValueError("Alignment has not passed input verification: "+str(bam))
        fragments.parent.mkdir()
        run([a.macs3,"filterdup","-i",*bams,"-f","BAMPE","-g","hs","--outdir",fragments.parent,
             "-o",fragments.name],work/"direct-filter.log")
        run([*java,"filterdup","--input",*bams,"--format","BAMPE","--gsize","hs","--out",work/"native-filter"],
            work/"native-filter.log")
        direct = describe_fragments(fragments)
        native = describe_fragments(work/"native-filter"/"fragments.bedpe")
        if native != direct:
            raise ValueError("Independent paired-fragment outputs differ")
        with (work/"native-filter"/"summary.tsv").open() as f:
            counts = next(csv.DictReader(f, delimiter="\t"))
        if sum(row[0] for row in direct.values()) != int(counts["retained_fragments"]):
            raise ValueError("Independent output census disagrees")
        result = dict(status="PASS", counts=counts, sorted_per_chromosome=direct,
                      identical_fragment_rows=True, original_sha256=digest(fragments))
    elif a.step in ("direct","package"):
        checked = json.loads((work/"filter.json").read_bytes())
        if checked["status"] != "PASS" or digest(fragments)!=checked["original_sha256"]:
            raise ValueError("Input changed after original/Java duplicate filter comparison")
        output = work/a.step
        if a.step == "direct":
            output.mkdir()
            cmd = [a.macs3,"hmmratac",*peak_flags,"--outdir",output]
        else:
            cmd = [*java,"hmmratac",*peak_flags,"--out",output,"--macs3",a.macs3,"--timeout-seconds","43200"]
        run(cmd, work/(a.step+".log"))
        output_files = {p.name:digest(p) for p in sorted(output.glob("run_*")) if p.is_file()}
        result = dict(status="PASS", files=output_files)
    else:
        direct = json.loads((work/"direct.json").read_bytes())["files"]
        package = json.loads((work/"package.json").read_bytes())["files"]
        peak = "run_accessible_regions.narrowPeak"
        if direct != package or peak not in direct or "run_states.bed" not in direct:
            raise ValueError("Original and packaged study outputs differ")
        with (work/"direct"/peak).open() as file:
            peaks = sum(1 for line in file if line.strip())
        result = dict(status="PASS", jar_sha256=digest(a.jar), real_public_study_accessions=[p.parent.name for p in bams],
                      alignment=[json.loads((p.parent/"align.json").read_bytes()) for p in bams],
                      trimming=[json.loads((p.parent/"trim.json").read_bytes()) for p in bams],
                      raw_conversion=[json.loads((p.parent/"convert.json").read_bytes()) for p in bams],
                      duplicate_filter=json.loads((work/"filter.json").read_bytes()),accessible_peaks=peaks,
                      original_and_packaged_files_byte_identical=True, output_sha256=direct,
                      authors_exact_peaks_available=False, genome="hg19 public Bowtie2 84-contig index",
                      peak_calling="MACS3 3.0.3 default Gaussian HMMRATAC; --save-states diagnostic output",
                      interpretation="Reconstruction from both original technical runs; historical authors' precise parameters and peak files unavailable.")
    target=work/(a.step+".json")
    with target.open("x") as file:
        json.dump(result,file,indent=2)
        file.write("\n")
    print(a.step,result["status"],flush=True)


if __name__=="__main__":
    main()
