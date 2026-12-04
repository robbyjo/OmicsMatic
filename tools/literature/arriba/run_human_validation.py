"""Replay a human GRCh37 MCF-7 or released BCR::ABL1 Arriba qualification profile."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

ASSEMBLY = "Homo_sapiens.GRCh37.dna.primary_assembly.fa"
ANNOTATION = "Homo_sapiens.GRCh37.87.chr.gtf"
PROFILES = {
    "1.2.0": ("2.5.3a", "46941c564a0d7419a72b838f7fbf2949695504a35a5d6ff9aa3bf54f4d8c16fb",
              "a3557d20d816f7e30723c48f56167a415dbe427ce968e2cc23bb7ca17a9b0127"),
    "2.3.0": ("2.7.3a", "eaa1e1c86762855cf5b5328092c3fa169a25ef4410732f4f98c0b21d89297d64",
              "f8f8e05cf4a46762d9fb06b58b87772912ad5bdc9befc835e69036cdc9e8afa5"),
}


def sha(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(4 * 1024 ** 2), b""):
            h.update(block)
        return h.hexdigest()


def run(args):
    work = args.work.resolve()
    v = args.version
    star_v, star_sha, caller_sha = PROFILES[v]
    prefix = args.prefix.expanduser()
    star = prefix / "star" / star_v / "bin/STAR"
    arriba = prefix / "arriba" / v / "bin/arriba"
    if sha(star) != star_sha or sha(arriba) != caller_sha:
        raise ValueError("The selected STAR or Arriba executable differs from the source release")
    refs = work / "refs"
    fasta = refs / ASSEMBLY
    gtf = refs / ANNOTATION
    index = refs / ("index-STAR-" + star_v)
    case = v + "-" + args.dataset
    aligned = work / "aligned" / case
    out = {"index": index, "align": aligned, "direct": work / "direct" / case,
           "packaged": work / "packaged" / case}[args.phase]
    if out.exists():
        raise FileExistsError("Supply a fresh directory for this stage: " + str(out))
    if args.phase != "packaged":
        out.mkdir(parents=True)
    else:
        out.parent.mkdir(parents=True, exist_ok=True)
    if args.phase == "index":
        command = [star, "--runMode", "genomeGenerate", "--genomeDir", index, "--genomeFastaFiles", fasta,
                   "--sjdbGTFfile", gtf, "--sjdbOverhang", "100", "--limitGenomeGenerateRAM", "60000000000",
                   "--runThreadN", str(args.threads),
                   "--outFileNamePrefix", str(out) + "/"]
    elif args.phase == "align":
        reads = ([work / "reads" / ("SRR064286_" + str(i) + ".fastq.gz") for i in (1, 2)]
                 if args.dataset == "mcf7" else
                 [work / "controls" / v / "test" / ("read" + str(i) + ".fastq.gz") for i in (1, 2)])
        command = [star, "--runThreadN", str(args.threads), "--genomeDir", index, "--genomeLoad", "NoSharedMemory",
                   "--readFilesIn", *reads, "--readFilesCommand", "zcat", "--outSAMtype", "BAM", "Unsorted",
                   "--outSAMunmapped", "Within", "--outBAMcompression", "1", "--outFileNamePrefix", str(out) + "/",
                   "--chimSegmentMin", "10", "--chimJunctionOverhangMin", "10", "--chimScoreDropMax", "30",
                   "--chimScoreJunctionNonGTAG", "0", "--chimScoreSeparation", "1", "--chimSegmentReadGapMax", "3",
                   "--alignSJstitchMismatchNmax", "5", "-1", "5", "5"]
        if v == "1.2.0":
            command += ["--outFilterMultimapNmax", "1", "--outFilterMismatchNmax", "3", "--chimScoreMin", "1",
                        "--chimOutType", "SeparateSAMold"]
        else:
            # STAR 2.7.3a rejects supplementary BAM output with chimeric multimapping above zero.
            command += ["--outFilterMultimapNmax", "50", "--peOverlapNbasesMin", "10",
                        "--alignSplicedMateMapLminOverLmate", "0.5", "--chimOutType", "WithinBAM", "HardClip",
                        "--chimMultimapNmax", "0"]
    else:
        bam = aligned / "Aligned.out.bam"
        databases = refs / v
        blacklist = next(databases.glob("blacklist_*GRCh37*.tsv.gz"))
        if args.phase == "packaged":
            if args.jar is None:
                raise ValueError("--jar is required for a packaged comparison")
            command = ["java", "-jar", args.jar.resolve(), "arriba-call", "--version", v, "--bam", bam,
                       "--assembly", fasta, "--gtf", gtf, "--blacklist", blacklist, "--executable", arriba,
                       "--out", out]
        else:
            command = [arriba, "-x", bam, "-a", fasta, "-g", gtf, "-b", blacklist,
                       "-o", out / "fusions.tsv", "-O", out / "fusions.discarded.tsv"]
        if v == "1.2.0":
            chimeric = aligned / "Chimeric.out.sam"
            command += (["--chimeric", chimeric, "--fusion-transcript", "--peptide-sequence"]
                        if args.phase == "packaged" else ["-c", chimeric, "-T", "-P"])
        else:
            known = next(databases.glob("known_fusions_*GRCh37*.tsv.gz"))
            domains = next(databases.glob("protein_domains_*GRCh37*.gff3"))
            command += (["--known-fusions", known, "--tags", known, "--protein-domains", domains]
                        if args.phase == "packaged" else ["-k", known, "-t", known, "-p", domains])
    argv = [str(x) for x in command]
    print(json.dumps(argv), flush=True)
    subprocess.run(argv, cwd=work, check=True)
    if args.phase in ["direct", "packaged"]:
        # These receipts are beside the caller reports and never alter their contents.
        folder = out if args.phase == "direct" else out / "results"
        consumed = {"command": argv, "arriba_sha256": caller_sha,
                    "reports": {name: sha(folder / name) for name in ["fusions.tsv", "fusions.discarded.tsv"]}}
        if args.phase == "packaged":
            consumed["jar_sha256"] = sha(args.jar)
        with (out / "qualification-complete.json").open("x") as f:
            json.dump(consumed, f, indent=2)
            f.write("\n")
    if args.phase == "index":
        components = {}
        for path in sorted(index.iterdir()):
            if path.is_file() and not path.name.startswith("Log."):
                components[path.name] = {"bytes": path.stat().st_size, "sha256": sha(path)}
        if not {"Genome", "SA", "SAindex", "genomeParameters.txt", "chrName.txt"} <= components.keys():
            raise ValueError("Incomplete STAR reference index")
        record = {"star": star_v, "star_sha256": star_sha, "command": argv,
                  "assembly_sha256": sha(fasta), "annotation_sha256": sha(gtf), "components": components,
                  "scope": "Recorded component identities from the completed build. Rebuild from the pinned inputs. Genome parameters record local input paths."}
        with (work / ("index-manifest-" + star_v + ".json")).open("x") as f:
            json.dump(record, f, indent=2)
            f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=["index", "align", "direct", "packaged"], required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--version", choices=PROFILES, required=True)
    parser.add_argument("--prefix", type=Path, default=Path("~/.local/opt/omicsmatic"))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--dataset", choices=["release", "mcf7"], default="release")
    parser.add_argument("--jar", type=Path)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    run(args)
