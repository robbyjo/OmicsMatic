# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native counts with Jellyfish 2.2.10 and Locityper 0.18.0 on Linux.

Use Python 3.11+ without -O, GNU sort, samtools faidx, and a private TMPDIR.
Default inputs are synthetic. --reference selects the public hg38.chr21.fa
control from the Illumina hap.py example, with the exact digest checked below.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


REFERENCE = "634829fe7eba3074f481818a448f7e504e19bdcb992d3388aad4de034739e0b2"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run_suite(root, tools, public, log):
    env = {k: os.environ[k] for k in ("PATH", "LD_LIBRARY_PATH", "JAVA_TOOL_OPTIONS") if k in os.environ}
    env.update(HOME=str(root), TMPDIR=str(root), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               LC_ALL="C", RAYON_NUM_THREADS="1")
    jf, lc = tools["jellyfish"], tools["locityper"]
    results = {}

    def run(*args, dest=None, code=0):
        print("Run", *args, file=log, flush=True)
        with (dest or Path(os.devnull)).open("wb") as out:
            process = subprocess.run(args, cwd=root, env=env, stdin=subprocess.DEVNULL, stdout=out,
                                     stderr=log, timeout=1200)
        if process.returncode != code:
            raise RuntimeError(f"{args[0]} exited {process.returncode}, expected {code}")

    def java(folder, op, *args, code=0):
        run(tools["java"], "-jar", tools["jar"], "jellyfish", op, *args,
            "--out", root / folder, "--no-log", "--no-config", code=code)
        d = root / folder
        info = json.loads((d / "analysis-status.json").read_bytes())
        assert info["exit_code"] == code
        warning = (d / "WARNINGS.md").read_bytes()
        if code:
            assert (b"SKIP3" if code == 3 else b"FAIL2") in warning
            assert not any((d / f).exists() for f in ("counts.jf", "locus.tsv", "kmers.bin.lz4", "query.tsv"))
        return d

    for tool, token in ((jf, b"jellyfish 2.2.10"), (lc, b"locityper v0.18.0")):
        p = subprocess.run([tool, "--version"], cwd=root, env=env, capture_output=True, check=True, timeout=10)
        assert token in (p.stdout + p.stderr).splitlines(), "Check the original runtime version"

    ref, target, alleles = (root / f for f in ("reference.fa", "target.fa", "alleles.fa"))
    if public:
        assert sha(tools["reference"]) == REFERENCE
        shutil.copyfile(tools["reference"], ref)
        start = 20_000_001
    else:
        randomizer = random.Random(747)
        seq = "".join(randomizer.choices("ACGT", k=170000))
        ref.write_text(">chr21\n" + seq + "\n>chr22\n" + seq[:7600].lower() +
                       "NNNN\n" + "A" * 450 + "NACG\n>chrX\nTGTGTGTGTGTGTGTGTGTGTGTGT\n", encoding="ascii")
        start = 1
    run(tools["samtools"], "faidx", ref)
    location = f"chr21:{start}-{start+11999}"
    run(tools["samtools"], "faidx", ref, location, dest=target)
    original = "".join(target.read_text().splitlines()[1:]).upper()
    assert len(original) == 12000 and not set(original) - set("ACGT")
    altered = list(original)
    for i in range(250, 11900, 500):
        altered[i] = "ACGT"[("ACGT".index(altered[i]) + 1) % 4]
    alleles.write_text(">H1\n" + original + "\n>H2\n" + "".join(altered) + "\n", encoding="ascii")

    def compare_counts(label, k, lower, width):
        baseline = root / (label + ".jf")
        run(jf, "count", "-m", str(k), "-s", "40000000" if public else "300000",
            "-C", "-t", "1", "-L", str(lower), "--out-counter-len", str(width), "-o", baseline, ref)
        native = java(label, "count", "--reference", ref, "--k", str(k), "--lower-count", str(lower),
                      "--out-counter-len", str(width), "--memory-mib", "32" if public else "1")
        db = native / "counts.jf"
        with (native / "stats.tsv").open() as data:
            stats, = list(csv.DictReader(data, delimiter="\t"))
        stats = {key: int(value) for key, value in stats.items()}
        if width == 1:
            assert stats["clipped"] > 0 and b"SATURATED" in (native / "WARNINGS.md").read_bytes()
        # Different hash matrices give different binary order. Compare every sorted key/value pair.
        def inspect(db_file):
            raw = root / "dump.txt"
            ordered = root / "ordered.txt"
            run(jf, "dump", "-c", db_file, dest=raw)
            run(tools["sort"], "--parallel=1", "-S", "32M", "-T", root, raw, dest=ordered)
            raw.unlink()
            digest = sha(ordered)
            with ordered.open("rb") as f:
                size = sum(1 for _ in f)
            ordered.unlink()
            run(jf, "query", "-s", alleles, db_file, dest=root / "query.txt")
            answers = (root / "query.txt").read_text(encoding="ascii").splitlines()
            assert size == stats["stored"] > 0
            assert len(answers) == 2 * (12000 - k + 1)
            return digest, answers

        expected, queries = inspect(baseline)
        assert inspect(db) == (expected, queries), "Jellyfish could not reproduce Java counts"
        for name, path in (("source", baseline), ("native", db)):
            queried = java(label+"-"+name, "query", "--database", path, "--input", alleles)
            with (queried / "query.tsv").open() as f:
                got = [r["canonical_kmer"] + " " + r["raw_count"] for r in csv.DictReader(f, delimiter="\t")]
            assert got == queries, "Database query mismatch"
        results[label] = dict(stats=stats, sorted_pairs_sha256=expected, queries=len(queries),
                              query_sha256=sha(root / "query.txt"), native_sha256=sha(db),
                              pair_match=True, query_match=True)
        print(label, stats, flush=True)
        return baseline, db

    baseline, db = compare_counts("guide", 25, 2, 2)
    for name, database in (("source", baseline), ("native", db)):
        folder = root / ("panel-" + name)
        run(lc, "add", "-d", folder, "-r", ref, "-j", database,
            "-l", "DEMO", location, alleles, "-@", "1", "--jellyfish", jf)
        locus = folder / "loci/DEMO"
        assert (locus / "success").is_file()
        with gzip.open(locus / "haplotypes.fa.gz", "rt") as h:
            assert [s.split()[0] for s in h if s.startswith(">")] == [">H1", ">H2"]
        native = java("projection-" + name, "locus", "--database", database, "--locus", target,
                      "--haplotypes", alleles, "--compare", locus / "kmers.bin.lz4")
        assert b"verified_decompressed_panel: true" in (native / "manifest.yaml").read_bytes()
        results["projection-" + name] = dict(locus_sha256=sha(native / "locus.tsv"),
                                             panel_sha256=sha(native / "kmers.bin.lz4"),
                                             decoded_match=True, region=location)
    assert results["projection-native"] == results["projection-source"]

    if not public:
        compare_counts("unfiltered", 31, 1, 4)
        compare_counts("saturated", 7, 1, 1)
        truncated = root / "short.jf"
        truncated.write_bytes(db.read_bytes()[:-1])
        java("bad", "verify", "--database", truncated, code=2)
        java("missing", "count", "--reference", root / "absent.fa", code=3)
        no = root / "ambiguous.fa"
        no.write_text(">masked\n" + "N" * 60 + "\n", encoding="ascii")
        d = java("empty", "count", "--reference", no, "--memory-mib", "1")
        assert b"NO_RESULT" in (d / "WARNINGS.md").read_bytes() and not (d / "counts.jf").exists()
        previous = sha(db)
        run(tools["java"], "-jar", tools["jar"], "jellyfish", "count", "--reference", ref,
            "--out", db.parent, "--no-log", "--no-config", code=2)
        assert sha(db) == previous
        results.update(truncated="failed", missing="skipped", empty="no_result", existing="preserved")
    return results


def main():
    if not __debug__:
        raise SystemExit("Verification requires assertions. Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--reference", type=Path)
    commands = ("jellyfish", "java", "locityper", "samtools", "sort")
    for name in commands:
        parser.add_argument("--" + name, default=name)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new report path.")
    paths = {"jar": args.jar.resolve(strict=True), "verifier": Path(__file__).resolve(strict=True)}
    for name in commands:
        value = shutil.which(getattr(args, name))
        if not value:
            parser.error("Supply an installed executable for --" + name)
        paths[name] = Path(value).resolve(strict=True)
    if args.reference:
        paths["reference"] = args.reference.resolve(strict=True)
    before = {k: sha(v) for k, v in paths.items()}
    with tempfile.NamedTemporaryFile(mode="w", delete=False, prefix="jf-control-", suffix=".log") as log:
        try:
            with tempfile.TemporaryDirectory(prefix="jf-panel-") as tmp:
                cases = run_suite(Path(tmp), paths, bool(args.reference), log)
            assert before == {k: sha(v) for k, v in paths.items()}, "A runtime or input changed"
        except Exception:
            print("Inspect the private diagnostics at", log.name)
            raise
    Path(log.name).unlink()
    with args.out.open("x", encoding="utf8") as f:
        json.dump(dict(status="verified", inputs=before, cases=cases), f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
