"""Check archived sequencing metadata and paired FASTQ prefixes from three published studies."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zlib


SOURCES = {
    "P029": ("P029-ena.tsv", "GSE303345", "PRJNA1294875", {"SRR34663928": "yeast RNA"}),
    "P051": ("PRJNA1284218.tsv", "GSE301172", "PRJNA1284218",
             {"SRR34310014": "mouse sample tag", "SRR34310015": "mouse whole transcriptome"}),
    "P158": ("PRJNA1079385.tsv", "GSE256419", "PRJNA1079385",
             {"SRR28058323": "mouse ChIP input control, replicate 1"}),
}
COUNT = 128


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_table(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))


def summarize_series(raw, name, gse, project):
    runs = read_table((raw / name).read_bytes())
    if not runs or any(r["study_accession"] != project and r["secondary_study_accession"] != project for r in runs):
        raise ValueError(f"Missing project in ENA manifest: {project}")
    accessions = set()
    files = bases = spots = compressed_bytes = 0
    for r in runs:
        if r["run_accession"] in accessions or r["library_layout"] != "PAIRED":
            raise ValueError("Duplicated run or unexpected library layout")
        accessions.add(r["run_accession"])
        urls, sizes, checks = (r[k].split(";") for k in ("fastq_ftp", "fastq_bytes", "fastq_md5"))
        if len(urls) != 2 or len(sizes) != 2 or len(checks) != 2:
            raise ValueError("Expected exactly two archived FASTQ mates")
        for i, (url, size, md5) in enumerate(zip(urls, sizes, checks), 1):
            if not url.endswith(f"/{r['run_accession']}_{i}.fastq.gz") or int(size) < 1 or len(bytes.fromhex(md5)) != 16:
                raise ValueError("Unexpected FASTQ archive manifest")
            compressed_bytes += int(size)
        files += len(urls)
        spots += int(r["read_count"])
        bases += int(r["base_count"])
    soft = (raw / (gse + ".soft")).read_text(encoding="utf-8").splitlines()
    return dict(geo=gse, bioproject=project, geo_samples=sum(line.startswith("!Series_sample_id = ") for line in soft),
                ena_biosamples=len({r["sample_accession"] for r in runs}),
                ena_experiments=len({r["experiment_accession"] for r in runs}), ena_runs=len(runs),
                instruments=sorted({r["instrument_model"] for r in runs}), layouts=sorted({r["library_layout"] for r in runs}),
                archive_fastqs=files, compressed_bytes=compressed_bytes, ena_read_count_sum=spots, ena_base_count_sum=bases,
                runs_with_submitted_files=sum(bool(r["submitted_ftp"]) for r in runs),
                geo_supplements=[s.split(" = ", 1)[1].split("/")[-1] for s in soft if s.startswith("!Series_supplementary_file = ")])


def observe(raw, accession, mate):
    data = (raw / f"{accession}_{mate}.gz.prefix").read_bytes()
    lines = zlib.decompressobj(31).decompress(data).split(b"\n")
    if len(lines) <= 4 * COUNT:
        raise ValueError(f"Too few complete records for {accession}")
    ids, lengths, base_counts, qsums, depth = [], Counter(), [], [], []
    for i in range(0, COUNT * 4, 4):
        header, seq, sep, qual = lines[i:i + 4]
        rid = header.split()[0].decode("ascii")
        if not rid.startswith("@" + accession + ".") or not sep.startswith(b"+") or not seq or len(seq) != len(qual):
            raise ValueError("Invalid archive FASTQ")
        if min(qual) < 33 or max(qual) > 126 or set(seq) - set(b"ACGTN"):
            raise ValueError("Unexpected base or quality encoding")
        ids.append(rid)
        lengths[len(seq)] += 1
        for cycle, (nt, q) in enumerate(zip(seq, qual)):
            if cycle == len(depth):
                depth.append(0)
                qsums.append(0)
                base_counts.append(Counter())
            depth[cycle] += 1
            qsums[cycle] += q - 33
            base_counts[cycle][chr(nt)] += 1
    if len(set(ids)) != COUNT:
        raise ValueError("Duplicate record names within prefix")
    fq = b"\n".join(lines[:4 * COUNT]) + b"\n"
    measurements = dict(records=COUNT, bases=sum(depth), length_counts=dict(sorted(lengths.items())),
                        first_records_fastq_sha256=digest(fq))
    return fq, ids, measurements, (depth, qsums, base_counts)


def check_qc(jar, java, work, accession, observations):
    command = [java, "-jar", str(jar.resolve()), "sequence-qc", "--method", "fastqc", "--engine", "native"]
    for i, (fq, *_) in enumerate(observations, 1):
        path = work / f"{accession}_{i}.fastq"
        with path.open("xb") as handle:
            handle.write(fq)
        command.extend(["--reads" if i == 1 else "--reads2", str(path.resolve())])
    report = work / accession
    subprocess.run(command + ["--out", str(report.resolve())], check=True)
    counts = read_table((report / "results.tsv").read_bytes())
    if len(counts) != 2:
        raise ValueError("Missing mate report")
    compared = []
    for i, ((_, _, reference, cycle_stats), row) in enumerate(zip(observations, counts), 1):
        label = f"read{i}"
        folder = report / label
        lengths_file = folder / "lengths.tsv"
        lengths = {int(r["length"]): int(r["reads"]) for r in read_table(lengths_file.read_bytes())}
        expected = reference["length_counts"]
        if (row["sample"], int(row["reads"]), int(row["bases"]), int(row["minimum_length"]), int(row["maximum_length"]), lengths) != (
                label, COUNT, reference["bases"], min(expected), max(expected), expected):
            raise ValueError(f"Native read summary or histogram differs: {accession} mate {i}")
        depths, sums, bases = cycle_stats
        positions = read_table((folder / "per-base.tsv").read_bytes())
        if len(positions) != len(depths):
            raise ValueError("Unexpected number of cycle rows")
        for cycle, (p, depth, qsum, nt) in enumerate(zip(positions, depths, sums, bases), 1):
            if (int(p["base"]) != cycle or int(p["observations"]) != depth or int(p["other_iupac"]) != 0
                    or abs(float(p["mean_phred"]) - qsum/depth) > 1e-12
                    or any(int(p[key]) != nt[key] for key in "ACGTN")):
                raise ValueError(f"Cycle {cycle} differs: {accession} mate {i}")
        compared.append(dict(mate=i, cycles_checked=len(positions), results_sha256=digest((report / "results.tsv").read_bytes()),
                             lengths_sha256=digest(lengths_file.read_bytes()), per_base_sha256=digest((folder / "per-base.tsv").read_bytes())))
    return compared


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, help="Directory containing restored original reference objects")
    parser.add_argument("out", type=Path, help="New JSON result path")
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--jar", type=Path, help="Verify the packaged native sequence-qc workflow")
    parser.add_argument("--java", default="java")
    parser.add_argument("--work", type=Path, help="New directory for packaged QC products")
    args = parser.parse_args()
    if bool(args.jar) != bool(args.work) or args.out.exists():
        parser.error("Use --jar with --work, and supply a new output path")
    for r in json.loads(args.inputs.read_bytes()):
        data = (args.raw / r["name"]).read_bytes()
        if (len(data), digest(data)) != (r["bytes"], r["sha256"]):
            raise ValueError("Different reference bytes: " + r["name"])
    if args.work:
        args.work.mkdir()
    studies = {}
    for paper, (manifest, gse, project, selected) in SOURCES.items():
        series = summarize_series(args.raw, manifest, gse, project)
        prefixes = {}
        run_rows = {r["run_accession"]: r for r in read_table((args.raw / manifest).read_bytes())}
        for accession, label in selected.items():
            row = run_rows[accession]
            observations = [observe(args.raw, accession, i) for i in (1, 2)]
            if observations[0][1] != observations[1][1]:
                raise ValueError(f"Mate identity or order differs: {accession}")
            result = dict(study_library=label, biosample=row["sample_accession"], experiment=row["experiment_accession"],
                          source_first_n_pairs=COUNT, matching_pair_names=COUNT, mates=[x[2] for x in observations])
            if args.jar:
                result["packaged_qc"] = check_qc(args.jar, args.java, args.work, accession, observations)
            prefixes[accession] = result
        studies[paper] = dict(series=series, public_fastq_prefixes=prefixes)
    report = dict(study_inputs_sha256=digest(args.inputs.read_bytes()), studies=studies,
                  total_paired_records=sum(r["matching_pair_names"] for study in studies.values()
                                           for r in study["public_fastq_prefixes"].values()),
                  original_bcl_conversion="SKIPPED: study instrument run folders and original sample sheets unavailable")
    if args.jar:
        report.update(jar_sha256=digest(args.jar.read_bytes()), packaged_qc="PASS")
    with args.out.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(report, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
