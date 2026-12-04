"""Reproduce Strobealign comparisons on public human reads. Run each stage in the same directory."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
from itertools import zip_longest
import subprocess as sp


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(f):
    with Path(f).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(args, log, stdout=None):
    with open(log, "wb") as err:
        if stdout is None:
            sp.run(args, check=True, stderr=err)
        else:
            with open(stdout, "xb") as out:
                sp.run(args, check=True, stdout=out, stderr=err)


def prepare(rt, references):
    for name, info in references.items():
        require(digest(name) == info["sha256"], "Reference differs: " + name)
    sam = rt["0.13.0"] / "samtools"
    for name in ["MUC5AC", "MUC5B", "background", "TNNT1"]:
        # Collation is required for SAMtools fastq to preserve both ends of each complete pair.
        bam = "HG00096." + name + ".bam"
        collated = name + ".collated.bam"
        run([sam, "collate", "-o", collated, bam], name + ".collate.log")
        run([sam, "fastq", "-n", "-1", name + ".r1.fq.gz", "-2", name + ".r2.fq.gz",
             "-s", name + ".single.fq.gz", "-0", os.devnull, collated], name + ".fastq.log")
        with gzip.open(name + ".r1.fq.gz", "rb") as a, gzip.open(name + ".r2.fq.gz", "rb") as b, gzip.open(name + ".pairs.fq.gz", "wb") as out:
            while True:
                one = a.readline()
                two = b.readline()
                require(bool(one) == bool(two), "Mate count differs")
                if not one:
                    break
                require(one.split()[0] == two.split()[0], "Paired read identifiers differ")
                out.write(one + b"".join(a.readline() for _ in range(3)))
                out.write(two + b"".join(b.readline() for _ in range(3)))
        if name in {"MUC5AC", "MUC5B"}:
            run([rt["0.13.0"] / "locityper", "recruit", "-s", name + ".fa.gz", "-i",
                 name + ".r1.fq.gz", name + ".r2.fq.gz", "-o", name + ".recruited.fq.gz", "-@", "1"],
                name + ".recruit.log")


# Independent upstream invocations, written from the original Rust call sites.
def cases():
    for edition in ("0.11.0", "0.13.0"):
        for name, count in (("MUC5AC", 86), ("MUC5B", 82)):
            reference = name + ".fa.gz"
            with gzip.open(reference, "rb") as f:
                require(sum(line.startswith(b">") for line in f) == count, "Study panel changed")
            limit = min(30000, count * 30) if edition == "0.11.0" else min(25000, count * 4)
            opts = ["-M", str(limit), "-N", str(limit)]
            if edition == "0.13.0":
                opts.extend(["-R", str(max(3, min(25000, count * 4 // 100 + 1)))])
            fq = name + ".recruited.fq.gz"
            yield edition, name, reference, ["--reads1", fq, "--interleaved", "true", "--profile", "locityper-target",
                                            "--mean-read-length", "150"], ["--no-progress", *opts, "-S", "0.5", "-f", "0.001",
                                            "-k", "15", "--eqx", "-r", "150", "-t", "1", reference, fq]
        reference = "chr17.fa.gz"
        extra = ["-R", "0"] if edition == "0.11.0" else []
        yield edition, "background", reference, ["--reads1","background.r1.fq.gz","--reads2","background.r2.fq.gz",
              "--profile","locityper-background","--mean-read-length","150"], ["-N","0",*extra,"-U","-f","0.001","--eqx","-t","1",
              "-r","150","--no-progress","--interleaved",reference,"background.pairs.fq.gz"]
    yield "0.11.0","standard-paired","chr11.fa.gz",["--reads1","MUC5AC.r1.fq.gz","--reads2","MUC5AC.r2.fq.gz"],[
          "-t","1","chr11.fa.gz","MUC5AC.r1.fq.gz","MUC5AC.r2.fq.gz"]
    yield "0.13.0","standard-single","chr19.fa.gz",["--reads1","TNNT1.r1.fq.gz"],["-t","1","chr19.fa.gz","TNNT1.r1.fq.gz"]


def direct(rt):
    for version, label, _, _, args in cases():
        key = version + "-" + label
        run([rt[version] / "strobealign", *args], key + ".direct.log", key + ".sam")


def canonical(stream):
    for line in stream:
        if line.startswith(b"@PG\t"):
            yield b"\t".join(v for v in line.rstrip(b"\n").split(b"\t") if not v.startswith(b"CL:")) + b"\n"
        else:
            yield line


def edge_cases(jar, rt):
    base = Path("edge-cases")
    base.mkdir()
    exe = rt["0.13.0"] / "strobealign"
    # An otherwise valid all-N read exercises both unmapped SAM publication paths.
    r1, r2 = base / "one.fq", base / "two.fq"
    r1.write_text("@read/1\n" + "N" * 150 + "\n+\n" + "I" * 150 + "\n")
    r2.write_text("@other/2\n" + "A" * 150 + "\n+\n" + "I" * 150 + "\n")
    args = ["java","-jar",jar,"strobealign","--edition","0.13.0","--executable",exe,
            "--reads1",r1,"--reference","MUC5AC.fa.gz","--threads","1"]
    counts = {}
    for profile, expected in (("standard",1),("locityper-background",0)):
        dest = base / profile
        p = sp.run([*args,"--profile",profile,"--mean-read-length","150","--out",dest],capture_output=True,text=True)
        require(p.returncode == 0 and "No primary read ends mapped" in p.stderr and (dest/"WARNINGS.md").is_file(), profile)
        flags = json.loads((dest/"results/flagstat.json").read_bytes())["QC-passed reads"]
        require(flags["total"] == expected and flags["mapped"] == 0, "Unmapped records differ")
        counts[profile] = flags["total"]
    dest = base / "bad-pair"
    bad = sp.run([*args,"--reads2",r2,"--out",dest],capture_output=True,text=True)
    require(bad.returncode == 2 and "Mate count, name or ordering differs" in bad.stderr
            and (dest/"WARNINGS.md").is_file() and not (dest/"results").exists(), "Invalid mate file admitted")
    return dict(unmapped_sam_records=counts, zero_mapping_warning=True, invalid_pair_exit=2)

def compare(jar, rt):
    results = {}
    for version, label, ref, options, _ in cases():
        key = version + "-" + label
        target = Path(key + ".packaged")
        run(["java", "-Xmx1g", "-jar", jar, "strobealign", "--executable", rt[version] / "strobealign",
             "--edition", version, "--reference", ref, "--threads", "1", *options, "--out", target],
            key + ".cli.log", key + ".stdout")
        sam = target / "results/alignments.sam"
        expected = key + ".sam"
        records = 0
        with sam.open("rb") as a, open(expected, "rb") as b:
            for x, y in zip_longest(canonical(a), canonical(b)):
                require(x is not None and x == y, f"{key} SAM difference after {records} alignments")
                records += not x.startswith(b"@")
        reference = json.loads(sp.check_output([rt["0.13.0"] / "samtools","flagstat","-O","json",expected]))
        actual = json.loads((target / "results/flagstat.json").read_bytes())
        for group, metrics in reference.items():
            require(set(metrics) == set(actual[group]), "Flagstat categories differ")
            for k, v in metrics.items():
                got = actual[group][k]
                ok = abs(v-got) < 0.011 if isinstance(v,float) else v == got
                require(ok, f"{key} {group} {k}: {v} vs {got}")
        g = reference["QC-passed reads"]
        require(records == g["total"] and g["primary mapped"] > 0, "No usable human alignments")
        if label in {"MUC5AC", "MUC5B"}:
            require(g["secondary"] > 0 and g["paired in sequencing"] == 0, "Missing independent multi-haplotype alignments")
        results[key] = {k:g[k] for k in ("total", "primary", "secondary", "mapped", "primary mapped", "paired in sequencing", "properly paired")}
    for label, edition, exe in (("missing", "0.11.0", Path("absent").absolute()), ("wrong-version", "0.13.0", rt["0.11.0"]/"strobealign")):
        dest = Path(label)
        p = sp.run(["java","-jar",jar,"strobealign","--edition",edition,"--executable",exe,"--reference","chr19.fa.gz",
                    "--reads1","TNNT1.r1.fq.gz","--out",dest],capture_output=True,text=True)
        require(p.returncode == 3 and "SKIPPED" in p.stderr and not (dest/"results").exists(), label)
    return dict(jar_sha256=digest(jar), runtime_sha256={v:digest(p/"strobealign") for v,p in rt.items()}, comparisons=results,
                all_alignment_lines_matched=True, flagstat_compared=True, ignored_header_fields=["@PG CL"],
                missing_runtime_exit=3, wrong_version_exit=3, controls=edge_cases(jar, rt))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare","direct","compare"])
    parser.add_argument("--legacy-bin", type=Path, required=True)
    parser.add_argument("--modern-bin", type=Path, required=True)
    parser.add_argument("--references", type=Path, default=Path("REFERENCE-GCS.json"))
    parser.add_argument("--jar", type=Path, default=Path("omicsmatic-0.4.1.jar"))
    args = parser.parse_args()
    runtime = {"0.11.0":args.legacy_bin.resolve(), "0.13.0":args.modern_bin.resolve()}
    if args.stage == "prepare":
        prepare(runtime,json.loads(args.references.read_bytes()))
    elif args.stage == "direct":
        direct(runtime)
    else:
        print(json.dumps(compare(args.jar.resolve(),runtime),indent=2))
