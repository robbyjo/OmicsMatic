"""Compare native MetaBAT2 tables to the v2.12.1 JGI binary and Perl helper on deterministic BAM controls."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess

CONTIGS = [("alpha", 5123), ("blank", 248), ("beta", 997), ("edge-equality", 151),
           ("short", 61), ("tail", 700), ("uncovered", 333), ("onebase", 1), ("trailing-one", 1)]
PANELS = {
    "default": ({}, []),
    "all-bases": ({"include-edge-bases": "true"}, ["--includeEdgeBases"]),
    "no-variance": ({"no-variance": "true"}, ["--noIntraDepthVariance"]),
    "all-bases-no-variance": ({"no-variance": "true", "include-edge-bases": "true"},
                              ["--noIntraDepthVariance", "--includeEdgeBases"]),
    "edge7": ({"max-edge-bases": 7}, ["--maxEdgeBases", 7]),
    "full-identity": ({"percent-identity": 100}, ["--percentIdentity", 100]),
    "identity0": ({"percent-identity": 0}, ["--percentIdentity", 0]),
    "filtered": ({"min-mapq": 24, "percent-identity": 90, "min-contig": 333},
                 ["--minMapQual", 24, "--percentIdentity", 90, "--minContigLength", 333]),
    "assembly": ({"assembly": "assembly.fa"}, ["--referenceFasta", "assembly.fa"]),
    "assembly-no-variance": ({"assembly": "assembly.fa", "no-variance": "true"},
                             ["--referenceFasta", "assembly.fa", "--noIntraDepthVariance"]),
}

def run(cmd, work):
    result = subprocess.run([str(x) for x in cmd], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode:
        raise RuntimeError(f"{cmd}: exit {result.returncode}\n{result.stderr.decode(errors='replace')[-2000:]}")
    return result

def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()

def make_inputs(work, samtools):
    # Artificial contigs and alignments test coverage arithmetic and contain no biological sequence sources.
    (work / "assembly.fa").write_text("".join(f">{name}\n{'A' * length}\n" for name, length in CONTIGS))
    (work / "bams.list").write_text("one.bam\ntwo.bam\n")
    (work / "bins.list").write_text("one bin.fa\ntwo bin.fa\nempty.fa\nincomplete.fa\n")
    for file, ids in [("one bin.fa", ["alpha", "short", "blank"]), ("two bin.fa", ["beta", "tail", "alpha", "alpha"]),
                      ("empty.fa", []), ("incomplete.fa", ["unlisted", "edge-equality", "uncovered"])]:
        (work / file).write_text("".join(f">{sid} description\nA\n" for sid in ids))
    for sample, seed in [("one", 1), ("two", 2)]:
        rng = random.Random(seed)
        header = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{name}\tLN:{n}\n" for name, n in CONTIGS)
        records = []
        for target, (name, n) in enumerate(CONTIGS):
            if name in ("blank", "uncovered", "trailing-one"):
                continue
            if name == "onebase":
                records.append((target, 1, "tiny\t0\tonebase\t1\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0"))
                continue
            for j in range(70):
                length = min(n - 8, rng.randint(24, 105) if seed == 1 else rng.randint(16, 77))
                cigar, query, consumed = str(length) + "M", length, length
                substitutions = j % 6
                nm = substitutions
                if j % 9 == 2:
                    cigar = f"3S{length}M"; query += 3
                elif j % 9 == 3:
                    cigar = f"10M2I{length-10}M"; query += 2; nm += 2
                elif j % 9 == 4:
                    cigar = f"10M1D{length-10}M"; consumed += 1; nm += 1
                elif j % 9 == 5:
                    cigar = f"{length-substitutions}=" + (f"{substitutions}X" if substitutions else "")
                elif j % 9 in (6, 7) and substitutions >= 2:
                    cigar = (f"1X{length-1}M" if j % 9 == 6 else f"{length-1}M1X")
                pos = rng.randint(1, n - consumed + 1)
                sequence = "A" * (query - substitutions) + "T" * substitutions
                if cigar.startswith("1X"):
                    sequence = "T" + "A" * (query - substitutions) + "T" * (substitutions - 1)
                flag = [0, 0, 0, 0, 0, 0, 0, 16, 2048, 256, 512, 1024][j % 12]
                mq = [0, 20, 25, 60][j % 4]
                fields = [f"r{target}_{j}", flag, name, pos, mq, cigar, "*", 0, 0, sequence, "I" * query]
                if j % 13 != 0: fields.append(f"NM:i:{nm}")
                records.append((target, pos, "\t".join(map(str, fields))))
        records.sort(key=lambda record: (record[0], record[1]))
        contents = header + "".join(r[2] + "\n" for r in records) + "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tAAA\tIII\n"
        sam = work / (sample + ".sam")
        sam.write_text(contents)
        run([samtools, "view", "--no-PG", "-b", "-o", sample + ".bam", sam], work)
        sam.unlink()

def reference(work, jgi, helper, samtools):
    make_inputs(work, samtools)
    for panel, (_, flags) in PANELS.items():
        run([jgi, "--outputDepth", panel + ".tsv", *flags, "one.bam", "two.bam"], work)
    bins = (work / "bins.list").read_text().splitlines()
    # Perl warns for the intentionally absent contig; the original publishes zero contribution for this record.
    original = run(["perl", helper, "default.tsv", *bins], work)
    (work / "bin-depths.tsv").write_bytes(original.stdout)

def compare(args, work):
    java = [args.java, "-jar", Path(args.jar).resolve(), "metabat2"]
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=False)
    checks = {}
    for panel, (options, _) in PANELS.items():
        directory = out / panel
        flags = [str(x) for key, value in options.items() for x in ("--" + key, value)]
        run([*java, "depth", "--bams", "bams.list", "--out", directory, *flags], work)
        expected = (work / (panel + ".tsv")).read_text().splitlines()
        actual = (directory / "depth.tsv").read_text().splitlines()
        if expected != actual:
            pairs = [(i, x, y) for i, (x, y) in enumerate(zip(expected, actual)) if x != y]
            raise ValueError(f"{panel}: {len(expected)} vs {len(actual)} lines; {pairs[:5]}")
        assert (directory / "WARNINGS.md").is_file()
        checks[panel] = {"rows": len(expected) - 1, "fields": sum(len(x.split("\t")) for x in expected[1:]),
                         "sha256": digest(work / (panel + ".tsv"))}
    directory = out / "bin-depths"
    run([*java, "bin-depths", "--bins", "bins.list", "--depth", "default.tsv", "--out", directory], work)
    assert (directory / "bin-depths.tsv").read_text().splitlines() == (work / "bin-depths.tsv").read_text().splitlines()
    assert (directory / "WARNINGS.md").is_file()
    result = {"status": "PASS", "source_commit": "37db58fe3fda88f118dfdf18899d953eeac8e852",
              "jar_sha256": digest(Path(args.jar)), "depth_panels": checks, "bin_summary_rows": 4,
              "bin_summary_sha256": digest(work / "bin-depths.tsv"),
              "bam_sha256": {f.name: digest(f) for f in sorted(work.glob("*.bam"))}}
    Path(args.summary).write_text(json.dumps(result, indent=2) + "\n")

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=["reference", "compare"])
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--jgi", type=Path)
    ap.add_argument("--aggregate-perl", type=Path)
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--java", default="java")
    ap.add_argument("--jar", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--summary", type=Path)
    args = ap.parse_args()
    work = args.work.resolve()
    if args.mode == "reference":
        work.mkdir(exist_ok=False)
        reference(work, args.jgi.resolve(), args.aggregate_perl.resolve(), args.samtools)
    else:
        compare(args, work)

if __name__ == "__main__":
    main()
