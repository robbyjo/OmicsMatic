#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare INTERVAL junction pooling and explicit remapping with STAR 2.7.11b."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


# One-based inclusive GT-AG introns.
SITES = ((401, 600), (1501, 1750), (3201, 3375))
SUPPORT = {"A": (4, 2, 2), "B": (3, 4, 2), "C": (0, 0, 0)}
# Different start positions give distinct reads and a maximum overhang of 50.
LEFT = (50, 40, 43, 47)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def put(path, lines):
    with path.open("x", encoding="ascii", newline="\n") as out:
        for line in lines:
            out.write(line + "\n")
    return path


def lines(path):
    return path.read_text(encoding="ascii").splitlines()


def run(folder, cmd):
    proc = subprocess.run(list(map(str, cmd)), cwd=folder, timeout=240,
                          capture_output=True, text=True, errors="replace")
    require(proc.returncode == 0, f"Exit {proc.returncode} from {cmd[0]}: "
            f"{proc.stdout[-600:]} {proc.stderr[-1200:]}")
    return proc.stdout.strip()


def make_reference(folder):
    rng = random.Random(772391)
    dna = [rng.choice("ACGT") for _ in range(5000)]
    for start, end in SITES:
        # Mismatches on both sides of a shifted splice make the boundary unique.
        dna[start-2:start+1] = "CGT"
        dna[end-2:end+1] = "AGC"
    sequence = "".join(dna)
    path = put(folder / "reference.fa", [">chrRNA", sequence])
    return path, sequence


def make_reads(folder, sample, sequence, counts):
    fastq = []
    truth = []

    def add(name, pos, bases, cigar):
        require(len(bases) == 100, name)
        fastq.extend(["@" + name, bases, "+", "I" * 100])
        truth.append([name, "0", "chrRNA", str(pos), "255", cigar, "*", "0", "0", bases, "I" * 100])

    for i, ((start, end), count) in enumerate(zip(SITES, counts, strict=True)):
        for left in LEFT[:count]:
            pos = start - left
            bases = sequence[pos-1:start-1] + sequence[end:end+100-left]
            add(f"{sample}_site{i+1}_left{left}", pos, bases, f"{left}M{end-start+1}N{100-left}M")
    if not any(counts):
        add(sample + "_unspliced", 4101, sequence[4100:4200], "100M")
    return put(folder / (sample + ".fq"), fastq), truth


def read_sam(folder, truth):
    rows = [line.split("\t") for line in lines(folder / "rna.Aligned.out.sam")
            if not line.startswith("@")]
    require([r[:11] for r in rows] == truth, f"{folder.name}: ordered reads differ from splice truth")
    for row in rows:
        require("NH:i:1" in row[11:] and "NM:i:0" in row[11:], f"Unexpected alignment {row[0]}")
    return [r[:11] + sorted(r[11:]) for r in rows]


def site_line(start, end):
    return f"chrRNA\t{start}\t{end}\t1"


def check_sj(folder, counts, annotated):
    rows = lines(folder / "rna.SJ.out.tab")
    expected = [
        f"{site_line(start, end)}\t1\t{known}\t{n}\t0\t50"
        for (start, end), known, n in zip(SITES, annotated, counts, strict=True) if n
    ]
    require(rows == expected, f"{folder.name}: unexpected SJ.out.tab {rows}, expected {expected}")
    return rows


def check(args, folder):
    def packaged(name, method, *options):
        dest = folder / name
        cmd = [args.java, "-jar", args.jar, "star-tools", "--method", method, "--out", dest, "--no-config"]
        if method != "junctions":
            cmd.extend(["--star", args.star, "--threads", "1"])
        run(folder, [*cmd, *options])
        return dest

    version = run(folder, [args.star, "--version"])
    require(version == "2.7.11b", f"Expected STAR 2.7.11b, found {version}")
    fasta, sequence = make_reference(folder)
    index = packaged("indexbundle", "index", "--reference", fasta, "--memory-mb", "512")
    genome = index / "index"
    dictionary = genome / "chrNameLength.txt"
    require(lines(dictionary) == ["chrRNA\t5000"], "Unexpected STAR chromosome dictionary")
    results = {}
    samples = ["sample_id\tpath"]
    for name, counts in SUPPORT.items():
        fastq, truth = make_reads(folder, name, sequence, counts)
        first = packaged("first_" + name, "align", "--index", index, "--reads", fastq, "--sample", name)
        reads = read_sam(first, truth)
        rows = check_sj(first, counts, (0, 0, 0))
        results[name] = dict(fastq_sha256=sha(fastq), records=len(reads), junctions=rows)
        samples.append(f"{name}\t{first.name}/rna.SJ.out.tab")

    sample_file = put(folder / "samples.tsv", samples)
    pooled = packaged("pooled", "junctions", "--samples", sample_file,
                      "--dictionary", dictionary, "--profile", "interval")
    # Site 1 qualifies twice and site 2 qualifies only in B. Site 3 must
    # never pass: four pooled reads, but just two reads in each sample.
    expected = [site_line(*s) for s in SITES[:2]]
    expected_six = sorted(row + "\t1\t0" for row in expected)
    filtered = lines(pooled / "SJ.filtered.tab")
    junctions = pooled / "junctions.tab"
    require(filtered == expected_six, f"Expected unique six-field C order, found {filtered}")
    require(lines(junctions) == expected, "Unexpected second-pass input or order")

    sample = "REPLAY"
    counts = (1, 1, 1)
    reads, truth = make_reads(folder, sample, sequence, counts)
    second = packaged("second", "align", "--index", index, "--reads", reads, "--sample", sample,
                      "--sj-junctions", junctions, "--sjdb-overhang", "99")
    require(lines(second / "junctions.tab") == expected, "Staged junctions changed")
    observed = read_sam(second, truth)
    sj = check_sj(second, counts, (1, 1, 0))

    # The oracle reads its own hand-constructed four-column file, never the Java output.
    direct = folder / "oracle"
    direct.mkdir()
    known = put(direct / "expected.tab", expected)
    run(direct, [
        args.star, "--genomeDir", genome.as_posix(), "--genomeLoad", "NoSharedMemory",
        "--readFilesIn", reads.as_posix(), "--runThreadN", "1", "--sjdbOverhang", "99",
        "--sjdbFileChrStartEnd", known.name, "--outFileNamePrefix", "rna.",
        "--outSAMtype", "SAM", "--outSAMorder", "PairedKeepInputOrder",
        "--outSAMunmapped", "Within", "KeepPairs", "--outSAMattributes", "NH", "HI",
        "AS", "nM", "NM", "MD", "--outSAMprimaryFlag", "OneBestScore",
        "--outSAMattrRGline", "ID:JL1", "SM:" + sample, "PL:ILLUMINA", "--runRNGseed", "777",
    ])
    require(read_sam(direct, truth) == observed, "Packaged second-pass SAM differs from direct STAR")
    require(check_sj(direct, counts, (1, 1, 0)) == sj, "Second-pass junctions differ")
    digest = hashlib.sha256(json.dumps(observed, separators=(",", ":")).encode("ascii")).hexdigest()
    return dict(runtime=version, synthetic=True, reference_sha256=sha(fasta), cases=dict(
        first_pass=results, interval=dict(filtered=filtered, junctions=expected),
        explicit_second_pass=dict(fastq_sha256=sha(reads), records=len(observed), junctions=sj,
                                  ordered_sam_sha256=digest, direct_star_matched=True)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "star", "report"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report filename")
    args.jar = args.jar.resolve(strict=True)
    for key in ("java", "star"):
        binary = shutil.which(str(getattr(args, key)))
        require(binary, f"Missing {key} executable")
        setattr(args, key, Path(binary).resolve())

    def hashes():
        return dict(jar_sha256=sha(args.jar), star_sha256=sha(args.star), verifier_sha256=sha(Path(__file__)))

    before = hashes()
    temp = Path(tempfile.gettempdir()).resolve()
    require(str(temp).isascii(), "Use an ASCII temporary directory for STAR")
    with tempfile.TemporaryDirectory(prefix="star-sj-", dir=temp) as scratch:
        comparison = check(args, Path(scratch))
    require(before == hashes(), "Validation inputs changed during comparison")
    with args.report.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(dict(**before, **comparison), out, sort_keys=True, indent=2)
        out.write("\n")
    print("STAR 2.7.11b matched both selected junctions and the rejected control.")


if __name__ == "__main__":
    main()
