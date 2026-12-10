"""Read the first 250,000 public paired spots from each GSE272900 library and quantify chromosome 22."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlencode
from urllib.request import urlopen

from p223_input_provenance import PAIRS, check_receipt, recipe, recipe_id
PROJECT = "PRJNA1139201"
FIELDS = "run_accession,sample_alias,library_layout,read_count,base_count,experiment_title"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_json(path, data):
    temp = path.with_suffix(".partial")
    temp.write_text(json.dumps(data, indent=2) + "\n")
    temp.replace(path)


def lookup():
    query = urlencode(dict(accession=PROJECT, result="read_run", fields=FIELDS, format="tsv"))
    with urlopen("https://www.ebi.ac.uk/ena/portal/api/filereport?" + query, timeout=90) as response:
        rows = sorted(csv.DictReader(io.StringIO(response.read().decode()), delimiter="\t"), key=lambda r: r["sample_alias"])
    if len(rows) != 16 or {r["run_accession"] for r in rows} != {f"SRR{i}" for i in range(29932330, 29932346)}:
        raise ValueError("Unexpected set of GSE272900 public run accessions")
    design = set()
    for i, row in enumerate(rows):
        m = re.search(r"iNeuron Day (0|10|20|26) Rep ([1-4])\b", row["experiment_title"])
        if not m or row["sample_alias"] != f"GSM{8414381+i}" or row["library_layout"] != "PAIRED" or int(row["read_count"]) < PAIRS:
            raise ValueError("Public library metadata changed: " + str(row))
        row["day"], row["replicate"] = map(int, m.groups())
        design.add((row["day"], row["replicate"]))
    if len(design) != len(rows):
        raise ValueError("Public study design has duplicate day/replicate pairs")
    return rows


def get_reads(root, toolkit, row):
    run = row["run_accession"]
    folder = root / "reads" / run
    folder.mkdir(parents=True, exist_ok=True)
    receipt = folder / "pairs.json"
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    if receipt.exists():
        record = json.loads(receipt.read_text())
        expected_files = {f"{run}_{i}.fastq.gz" for i in (1, 2)}
        if (record["metadata"] == row and record["source"] == url and set(record["sha256"]) == expected_files
                and (record["first_spot"], record["last_spot"], record["pairs"]) == (1, PAIRS, PAIRS) and all(digest(folder / f) == h for f, h in record["sha256"].items())):
            return record
        raise ValueError("Previously acquired read files changed: " + run)
    with (folder / "download.log").open("wb") as log:
        subprocess.run([toolkit, "--split-files", "--gzip", "-X", str(PAIRS), "--outdir", folder, url],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    files = [folder / f"{run}_{i}.fastq.gz" for i in (1, 2)]
    bases = [0, 0]
    with gzip.open(files[0], "rb") as left, gzip.open(files[1], "rb") as right:
        for spot in range(1, PAIRS + 1):
            expected = f"@{run}.{spot}".encode()
            for i, stream in enumerate((left, right)):
                head, seq, plus, qual = [stream.readline().rstrip(b"\r\n") for _ in range(4)]
                if head.split(maxsplit=1)[:1] != [expected] or not plus.startswith(b"+") or not seq or len(seq) != len(qual):
                    raise ValueError(f"Invalid paired read {run}.{spot}, mate {i+1}")
                bases[i] += len(seq)
        if left.read(1) or right.read(1):
            raise ValueError("Unexpected trailing reads for " + run)
    record = dict(metadata=row, source=url, first_spot=1, last_spot=PAIRS, pairs=PAIRS, bases=bases,
                  sha256={f.name: digest(f) for f in files})
    save_json(receipt, record)
    print(run, PAIRS, "verified pairs", flush=True)
    return record


def quantify(root, row, configuration):
    run = row["run_accession"]
    reads = root / "reads" / run
    info = json.loads((reads / "pairs.json").read_text())
    expected_mates = {f"{run}_{i}.fastq.gz" for i in (1, 2)}
    if (info["metadata"] != row or info["source"] != f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
            or set(info["sha256"]) != expected_mates or (info["first_spot"], info["last_spot"], info["pairs"]) != (1, PAIRS, PAIRS)):
        raise ValueError("Incorrect source FASTQ acquisition receipt for " + run)
    for file, expected in info["sha256"].items():
        if digest(reads / file) != expected:
            raise ValueError("FASTQ checksum mismatch: " + file)
    ref = root / "refs"
    settings = json.loads((ref / "references.json").read_text())
    chrom = settings["selected_contig"]
    bins = ref / "private-ubuntu/usr/bin"
    sample = root / "quant" / run
    sample.mkdir(parents=True, exist_ok=True)
    status = sample / "quant.json"
    if status.exists():
        data = json.loads(status.read_text())
        check_receipt(root, row, data, configuration, allow_legacy=False)
        return data
    bam = sample / "all.sorted.bam"
    args = [bins / "hisat2", *configuration["hisat2_args"], "-x", ref / "hisat-index/genome",
            "-1", reads / f"{run}_1.fastq.gz", "-2", reads / f"{run}_2.fastq.gz"]
    with (sample / "hisat2.log").open("wb") as log, subprocess.Popen(args, stdout=subprocess.PIPE, stderr=log) as align:
        try:
            subprocess.run(["samtools", *configuration["sort_args"], "-o", bam, "-"], stdin=align.stdout, check=True)
        finally:
            align.stdout.close()
        if align.wait() != 0:
            raise ValueError("HISAT2 failed: " + run)
    subprocess.run(["samtools", "index", bam], check=True)
    region = sample / "chr22.bam"
    subprocess.run(["samtools", *configuration["view_args"], region, bam, chrom], check=True)
    regional_records = int(subprocess.check_output(["samtools", "view", "-c", region], text=True))
    if not regional_records:
        raise ValueError("No observed chromosome 22 alignments for " + run)
    gtf = ref / "gencode.v31.chr22.gtf"
    with (sample / "stringtie.log").open("wb") as log:
        subprocess.run([bins / "stringtie", region, *configuration["stringtie_args"], "-G", gtf, "-o", sample / "assembled.gtf"],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    output_names = ["t_data.ctab", "i_data.ctab", "e_data.ctab", "e2t.ctab", "i2t.ctab"]
    record = dict(sample=row["sample_alias"], run=run, day=row["day"], replicate=row["replicate"], pairs=PAIRS,
                  chromosome_alignment_records=regional_records, reference_recipe_sha256=recipe_id(configuration), selected_contig=chrom, source_pairs=info["sha256"],
                  outputs={name: digest(sample / name) for name in output_names})
    save_json(status, record)
    print(run, regional_records, "chromosome 22 alignment records", flush=True)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["reads", "quantify"])
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--fastq-dump", type=Path)
    args = parser.parse_args()
    root = args.stage.resolve()
    if args.action == "reads":
        if not args.fastq_dump:
            parser.error("reads requires --fastq-dump")
        cohort = lookup()
        save_json(root / "samples.json", cohort)
        with ThreadPoolExecutor(2) as pool:
            results = list(pool.map(lambda r: get_reads(root, args.fastq_dump, r), cohort))
        save_json(root / "reads.json", results)
    else:
        cohort = json.loads((root / "samples.json").read_text())
        configuration = recipe(root)
        results = [quantify(root, row, configuration) for row in cohort]
        save_json(root / "quant.json", results)
        with (root / "samples.tsv").open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "directory"])
            writer.writerows([row["sample_alias"], "quant/" + row["run_accession"]] for row in cohort)
