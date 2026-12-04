"""Assemble verified P089 full-library, original-caller, packaged-caller and split-read results."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from open_cell_lines import RUNS, require
from run_human_validation import ANNOTATION, ASSEMBLY, sha


def parse(path):
    return json.loads(path.read_bytes())


def counted_fastq(file, expected_pairs):
    digest = hashlib.sha256()
    lines = 0
    with file.open("rb") as stream:
        first = stream.readline()
        stream.seek(0)
        for block in iter(lambda: stream.read(16 << 20), b""):
            digest.update(block)
            lines += block.count(b"\n")
        stream.seek(-4096, 2)
        last = stream.read().splitlines()[-4]
    run = file.name.split("_")[0]
    require(first.startswith(("@" + run + ".1 ").encode()) and
            last.startswith(("@" + run + "." + str(expected_pairs) + " ").encode()) and
            lines == 4 * expected_pairs, "Incomplete FASTQ library: " + file.name)
    return dict(file=file.name, bytes=file.stat().st_size, sha256=digest.hexdigest(), read_records=lines // 4)


def export_record(base):
    original = base / "originals"
    with (original / "P089-ENA.tsv").open(encoding="utf-8", newline="") as f:
        metadata = {row["run_accession"]: row for row in csv.DictReader(f, delimiter="\t")}
    cases = {}
    for cell in RUNS.values():
        run = cell["run"]
        ena = metadata[run]
        src = parse(base / (run + ".download.json"))
        sdl = parse(original / (run + ".sdl.json"))
        n, = [row for row in sdl["result"][0]["files"] if row["type"] == "sra"]
        require((n["md5"], int(n["size"])) == (src["md5"], src["bytes"]) and
                (src["sha256"], src["md5"]) == (cell["source_sha256"], cell["source_md5"]), "SRA source differs")
        fastqs = [counted_fastq(base / (run + "-fastq") / (run + "_" + str(i) + ".fastq"), cell["pairs"]) for i in (1, 2)]
        cases[run] = dict(accession=run, sample=ena["sample_accession"], geo=ena["experiment_title"].split(":")[1].strip(),
                          sample_name=ena["sample_title"], project=ena["study_accession"], library_strategy=ena["library_strategy"],
                          layout=ena["library_layout"], ena_read_pairs=int(ena["read_count"]), ena_bases=int(ena["base_count"]),
                          source_sra=src, fastqs=fastqs,
                          ncbi_fasterq_export_log=(base / (run + ".fasterq.log")).read_text().splitlines())
    return dict(sra_toolkit="3.2.1", toolkit_archive_sha256="e48add68c9a2ce8a38d1223e5b48a460201aa3e37db01c319fcbe7d758c67335",
                toolkit_source="https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.2.1/sratoolkit.3.2.1-ubuntu64.tar.gz",
                ena_query="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA854968&result=read_run", cases=cases)


def study(args):
    base = args.work.resolve()
    ref = args.references.resolve()
    archives = {obj["file"]: obj for obj in parse(base / "PAPER-REFERENCES-GCS.json")["objects"]}
    exported = parse(base / "READ-EXPORT.json")
    case_records = {}
    for cell, expected in RUNS.items():
        case = base / cell
        run = expected["run"]
        conversion = exported["cases"][run]
        meta = parse(case / "comparison.json")
        junction = parse(case / "junctions.json")
        vcf = parse(case / "vcf/comparison.json")
        phases = parse(base / (cell + ".phases.json"))
        require([p["phase"] for p in phases] == ["align", "call", "compare", "reads"] and
                all(p["exit"] == 0 for p in phases), "Missing completed phases: " + cell)
        require(meta["cell_line"] == junction["cell_line"] == cell and meta["processed_pairs"] == expected["pairs"] and
                all(q["read_records"] == expected["pairs"] for q in conversion["fastqs"]) and
                conversion["source_sra"]["sha256"] == archives[run + ".sra"]["sha256"] == expected["source_sha256"],
                "Study sample identity differs")
        for name, info in meta["tables"].items():
            require(sha(case / "upstream" / name) == sha(case / "packaged/results" / name) == info["sha256"],
                    "Scientific result changed: " + cell + "/" + name)
        exported_vcf = vcf["results"]["source_table"]
        passing = meta["tables"]["fusions.tsv"]
        require(vcf["jar_sha256"] == meta["package_sha256"] and exported_vcf["input_sha256"] == passing["sha256"] and
                exported_vcf["rows"] == passing["rows"] and exported_vcf["breakend_records"] == 2 * passing["rows"],
                "VCF export differs from the verified study caller output: " + cell)
        case_records[cell] = dict(public_source=conversion, caller_comparison=meta, independent_split_reads=junction,
                                  downstream_vcf_comparison=vcf,
                                  completed_phases=[{k: p[k] for k in ("phase", "started", "finished", "exit")} for p in phases])
    files = [ref / ASSEMBLY, ref / ANNOTATION, ref / (ASSEMBLY + ".fai"), ref / "index-STAR-2.7.3a/genomeParameters.txt"]
    for name in ("blacklist_hg19_hs37d5_GRCh37_v2.3.0.tsv.gz", "known_fusions_hg19_hs37d5_GRCh37_v2.3.0.tsv.gz",
                 "protein_domains_hg19_hs37d5_GRCh37_v2.3.0.gff3"):
        files.append(ref / "2.3.0" / name)
    return dict(paper="P089", doi="10.1038/s41588-023-01561-1", author_panel="Extended Data Fig. 7b",
                reported_features="PUBLISHED-FIGURES.json", raw_archives="PAPER-REFERENCES-GCS.json",
                same_input_check="A single complete STAR 2.7.3a alignment per cell line was supplied to the original Arriba 2.3.0 binary and the packaged public command. Both retained and discarded TSVs were read back and compared byte for byte by SHA-256.",
                article_scope="The paper names STAR 2.7.3a, Arriba 2.3.0 and IGV review. Exact RNA caller arguments, reference build, annotation, per-junction support counts and nucleotide coordinates are unreported.",
                reconstruction="The source GEO library-processing records document GRCh37 for expression quantification. The fusion replay uses GRCh37 Ensembl release 87, the original Arriba 2.3.0 release databases and demonstration settings, uncompressed FASTQs, and BAM compression level 1. The demonstration's later-STAR chimMultimapNmax=50 was rejected before mapping by STAR 2.7.3a with WithinBAM. The replay explicitly selects the 2.7.3a default chimMultimapNmax=0 to produce the hard-clipped chimeric BAM required by Arriba.",
                star_version_compatibility_source="https://github.com/alexdobin/STAR/blob/2.7.3a/source/ParametersChimeric_initialize.cpp",
                controlled_primary_tumors="The primary DLBCL cases reported in Extended Data Fig. 7c are distinct from these public cell lines. Their dbGaP reads require authorized access.",
                vcf_scope="Additional downstream qualification compares the original Arriba 2.3.0 VCF converter with native Java on each passing-call table. The paper does not report this export step.",
                sra_toolkit={k: v for k, v in exported.items() if k != "cases"},
                references={p.relative_to(ref).as_posix(): dict(bytes=p.stat().st_size, sha256=sha(p)) for p in files},
                results=case_records,
                recovery=[
                    "Restore the two public .sra files using the generation-qualified commands in PAPER-REFERENCES-GCS.json into a new WORK/originals. Confirm lengths, SHA-256 and NCBI MD5. Restore the exact Ensembl GRCh37.87 FASTA/GTF and upstream 2.3.0 blacklist/known/domain files listed in references.",
                    "Set REF to the restored references directory. Build index-STAR-2.7.3a with the checked STAR 2.7.3a genomeGenerate, sjdbOverhang=100 and the named GTF/FASTA. Use samtools faidx for the FASTA. Select the two program versions using the runtime instructions and set JAR to the verified OmicsMatic package.",
                    "For each RUN, create WORK/RUN-fastq and WORK/RUN-fasterq-tmp. Run fasterq-dump 3.2.1 --split-files --threads 6 --temp WORK/RUN-fasterq-tmp --outdir WORK/RUN-fastq WORK/originals/RUN.sra. Check the two expected FASTQ hashes and record counts.",
                    "For each CELL (SUDHL6 or RCK8), run open_cell_lines.py --phase PHASE --cell CELL --work WORK --references REF --jar JAR --threads 12 with PHASE successively align, call and compare. Use --runtime-prefix to select a nondefault qualified runtime root.",
                    "Run junction_reads.py --cell CELL --work WORK --references REF --out WORK/CELL/junctions.json. Compare the study-specific fields, all table hashes, matched regional calls and supporting template counts against results.",
                    "Run qualify_vcf.py table --script ORIGINAL_2.3.0_CONVERTER --jar JAR --calls WORK/CELL/upstream/fusions.tsv --assembly REF/Homo_sapiens.GRCh37.dna.primary_assembly.fa --out WORK/CELL/vcf to verify every downstream VCF byte."
                ])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=["export-record", "study"], required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--references", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.phase == "study" and args.references is None:
        parser.error("--references is required for the final study record")
    data = export_record(args.work) if args.phase == "export-record" else study(args)
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
        f.write("\n")
