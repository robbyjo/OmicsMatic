#!/usr/bin/env python3
"""Compare the packaged Java exporter with the unmodified Arriba 2.3.0 shell converter."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import random
import shutil
import subprocess

UPSTREAM_SHA = "66d53f014ac43f26187e702fb48fe68e586def4424e0092c776bac6b76c76c5b"


def digest(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def run(args, log, **options):
    with log.open("wb") as output:
        subprocess.run(args, stdout=output, stderr=subprocess.STDOUT, check=True, **options)


def compare(args, work, calls, source_ref, java_ref):
    shell_output = work / "original.vcf"
    run(["bash", args.script, source_ref, calls, shell_output], work / "original.log")
    run(["java", "-jar", args.jar, "arriba-vcf", "--no-config", "--input", calls,
         "--assembly", java_ref, "--out", work / "java"], work / "java.log")
    java_output = work / "java/results/fusions.vcf"
    a, b = digest(shell_output), digest(java_output)
    if a != b:
        raise ValueError(f"VCF bytes differ for {work.name}. Inspect {shell_output} and {java_output}.")
    with shell_output.open() as f:
        count = sum(not line.startswith("#") for line in f)
    return dict(input_sha256=digest(calls), rows=count // 2, breakend_records=count,
                equal_vcf_sha256=a, bytes=shell_output.stat().st_size)


def write_controls(reference, calls, template):
    generator = random.Random(230)
    with reference.open("w") as f:
        for chrom in ("chr1", "chr2"):
            f.write(f">{chrom} qualification control\n")
            for _ in range(2100):
                f.write("".join(generator.choices("acgtn", k=71)) + "\n")
    with template.open() as f:
        header = f.readline().rstrip("\n")
    cols = header.split("\t")
    with calls.open("w") as f:
        f.write(header + "\n")
        for i, (one, two, strand, site) in enumerate(itertools.product(
                ["upstream", "downstream"], ["upstream", "downstream"], ["+/+", "+/-"],
                ["both genic", "first intergenic", "second intergenic", "both intergenic"])):
            data = dict.fromkeys(cols, ".")
            data.update({"#gene1": "GENEA", "gene2": "GENEB", "strand1(gene/fusion)": strand,
                         "strand2(gene/fusion)": "+/+", "breakpoint1": f"chr1:{65530+i}",
                         "breakpoint2": f"chr2:{130985+i}", "gene_id1": "ID1", "gene_id2": "ID2",
                         "site1": "intergenic" if site in ("first intergenic", "both intergenic") else "CDS",
                         "site2": "intergenic" if site in ("second intergenic", "both intergenic") else "intron",
                         "confidence": ["low", "medium", "high"][i % 3], "direction1": one, "direction2": two,
                         "fusion_transcript": [".", "at|gc", "at|acgn|gc", "a|old|yrtg|c",
                                               "A||C", "a|n-?t|c"][i % 6]})
            f.write("\t".join(data[c] for c in cols) + "\n")


def controls(args, work):
    fasta, calls = work / "control.fa", work / "control.tsv"
    write_controls(fasta, calls, args.template)
    compressed = work / "control.fa.gz"
    with compressed.open("wb") as dest:
        subprocess.run(["bgzip", "-c", fasta], stdout=dest, check=True)
    results = {}
    for mode, master, sidecars in (
            ("plain_no_index", fasta, []), ("plain_indexed", fasta, [".fai"]),
            ("bgzf_no_indices", compressed, []), ("bgzf_fai_only", compressed, [".fai"]),
            ("bgzf_gzi_only", compressed, [".gzi"]), ("bgzf_indexed", compressed, [".fai", ".gzi"])):
        dest = work / mode
        dest.mkdir()
        original = dest / ("original" + "".join(master.suffixes))
        native = dest / ("native" + "".join(master.suffixes))
        shutil.copyfile(master, original)
        shutil.copyfile(master, native)
        if sidecars:
            subprocess.run(["samtools", "faidx", original], check=True)
            for suffix in [".fai", ".gzi"]:
                index = Path(str(original) + suffix)
                if suffix in sidecars:
                    shutil.copyfile(index, str(native) + suffix)
                elif index.exists():
                    index.unlink()
        record = compare(args, dest, calls, original, native)
        assert all(Path(str(native) + x).exists() == (x in sidecars) for x in (".fai", ".gzi"))
        results[mode] = {**record, "native_sidecars_unchanged": True}
    assert len({item["equal_vcf_sha256"] for item in results.values()}) == 1
    return results


def table(args, work):
    # samtools creates missing indices beside its input. Keep that action in this run directory.
    reference = work / args.assembly.name
    reference.symlink_to(args.assembly)
    for suffix in (".fai", ".gzi"):
        index = Path(str(args.assembly) + suffix)
        if index.is_file():
            Path(str(reference) + suffix).symlink_to(index)
    return {"source_table": compare(args, work, args.calls, reference, args.assembly)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for name in ["controls", "table"]:
        mode = modes.add_parser(name)
        mode.add_argument("--script", required=True, type=Path)
        mode.add_argument("--jar", required=True, type=Path)
        mode.add_argument("--out", required=True, type=Path)
        if name == "controls":
            mode.add_argument("--template", required=True, type=Path)
        else:
            mode.add_argument("--calls", required=True, type=Path)
            mode.add_argument("--assembly", required=True, type=Path)
    args = parser.parse_args()
    for name in vars(args):
        if isinstance(getattr(args, name), Path):
            setattr(args, name, getattr(args, name).resolve())
    assert digest(args.script) == UPSTREAM_SHA, "Supply the unmodified Arriba 2.3.0 conversion script."
    args.out.mkdir()
    result = (controls if args.mode == "controls" else table)(args, args.out)
    evidence = dict(original_script_sha256=UPSTREAM_SHA, jar_sha256=digest(args.jar),
                    samtools=subprocess.check_output(["samtools", "--version-only"], text=True).strip(),
                    results=result)
    (args.out / "comparison.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(json.dumps(evidence))


if __name__ == "__main__":
    main()
