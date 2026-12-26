"""Compare the two native MutPanning commands to pinned sources on generated data.

Use --upstream to download and execute the two pinned formatters, their reader,
pyliftover and the two original Java filters in an empty scratch directory.
Without --upstream the packaged regression uses fixed, previously checked outputs.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

MP = "https://raw.githubusercontent.com/vanallenlab/MutPanningV2/b0bb2430aa0ddd1f346259973249c6e89dc7564d/"
IO = "https://raw.githubusercontent.com/bbglab/intogen-plus/ac28bb1326985aa49103914ef3c6b8474e063d89/core/intogen_core/"
WHEEL = "https://files.pythonhosted.org/packages/b1/61/e3afcf369fe45223cfebfbb8cde46d521e2786889c1b3eed01ee08adb626/pyliftover-0.4.1-py3-none-any.whl"
SOURCES = {
    "Filter_Step2.java": (MP + "Filter_Step2.java", "2150fab231211963a1284705508537a77017597b5b56482dd98faacffcacfca7"),
    "Filter_Step3.java": (MP + "Filter_Step3.java", "7789a1e0c583754557b77e0272f17d292030c44b23a4a2657d995d47874f5080"),
    "intogen_core/readers.py": (IO + "readers.py", "a7aed9f31c23849aa40ebdfd29eb28fb943db87d3e23d1572e5f3bd0b3f652b7"),
    "mutpanning_muts.py": (IO + "formatters/mutpanning_muts.py", "b8ed9511b8285b604c2b33be89d5c6caf8012c97eb9363664cf0f36f84ed079f"),
    "mutpanning_samples.py": (IO + "formatters/mutpanning_samples.py", "fc422562893e5c5cba70caad9d76eeb24cd81315c03750edf6a19f4be6725633"),
    "lift.whl": (WHEEL, "49ef8938010d2e934abb483d3ef8073897ed6b88bcd978c486c8f7631c24dbc1"),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content.encode("utf-8"))


def fixtures(folder):
    post = folder / "PostSignFilter"
    ref = folder / "SignificanceFilter"
    raw = folder / "SignificanceRaw"
    chain = ("chain 100 chr1 200 + 0 100 chr1 200 + 10 110 1\n100\n\n"
             "chain 90 chr1 200 + 40 45 chr2 100 - 0 5 2\n5\n\n"
             "chain 80 chr2 100 + 0 10 chr3 100 - 2 12 3\n10\n\n")
    (folder / "liftover").mkdir()
    (folder / "liftover/hg38ToHg19.over.chain.gz").write_bytes(gzip.compress(chain.encode(), mtime=0))
    vep = "#Uploaded_variation\tLocation\tSYMBOL\tConsequence\tSTRAND\n"
    cases = [("A", "G", 1, 1), ("AT", "GG", 4, 1), ("TTT", "AAA", 10, 1),
             ("-", "A", 20, 1), ("TCG", "-", 30, 1), ("T", "C", 3, 2),
             ("T", "GG", 60, 1), ("A", "G", 41, 1), ("C", "T", 150, 1)]
    for i, (r, a, pos, chrom) in enumerate(cases):
        vep += f"v{i}__S{i // 2}__{r}__{a}__{pos}\t{chrom}:{pos}\tA\tmissense_variant\t{1 if i % 2 == 0 else -1}\n"
    write(folder / "TEST.parsed.tsv", vep)
    write(ref / "ApprovedSymbols.txt", "Symbol\tX\tY\tOld\tAliases\nA\tx\ty\tAA, AA2\tAAA\nR\tx\ty\tOLD\tRR\n")
    write(ref / "BlackList.txt", "Z\tother\nOLD\n")
    write(ref / "census.csv", "Symbol,id\nRR,1\n")
    table = "Name\tTargetSize\tTargetSizeSyn\tCount\tCountSyn\tSignificanceSyn\tFDRSyn\tSignificance\tFDR\n"
    for i, name in enumerate(["AA2", "B", "C", "D", "E", "F", "G", "Z", "R"]):
        syn = ".249" if name in ("G", "R") else ".25"
        table += f"{name}\t100\t20\t{5+i}\t2\t0.2\t{syn}\t0.0{i+1}\t0.1\n"
    for kind in ["", "Uniform"]:
        write(raw / f"Significance{kind}TEST.txt", table)
    fasta, pslx = "", "psLayout version 3\n\n----------------\n"
    for i, gene in enumerate(["B", "C", "D", "E", "F", "R"]):
        group = "TEST_Uniform" if gene == "F" else "TEST_"
        name = f"{group}:{gene}_alt_1;-12,12;4;1,{120+i},0"
        seq = "ACGTT" * 5
        fasta += f">{name}\n{seq}\n"
        strand = "-" if gene == "C" else "+"
        if strand == "-":
            seq = "AACGT" * 5
        at = {"D": 12, "E": 0}.get(gene)
        target = seq if at is None else seq[:at] + "T" + seq[at+1:]
        n = int(seq != target)
        pslx += (f"{25-n}\t{n}\t0\t0\t0\t0\t0\t0\t{strand}\t{name}\t25\t0\t25\tchr1\t1000\t100\t125\t1"
                 f"\t25,\t0,\t100,\t{seq},\t{target},\n")
    write(post / "Query.fa", fasta)
    write(post / "OutputBLAT.txt", pslx)


def upstream(folder, java, javac):
    for name, (url, want) in SOURCES.items():
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
        check(hashlib.sha256(data).hexdigest() == want, f"Source changed: {name}")
        (folder / name).parent.mkdir(exist_ok=True)
        (folder / name).write_bytes(data)
    write(folder / "Reference.java", """class Reference {
    public static void main(String[] args) {
        String[] names = {"TEST"};
        boolean[] uniform = {true};
        String[] paths = {"./", "", "./"};
        Filter_Step2.main(paths,names,uniform);
        Filter_Step3.main(paths,names,uniform);
    }
}
""")
    subprocess.run([javac, "-encoding", "UTF-8", "Reference.java", "Filter_Step2.java", "Filter_Step3.java"],
                   cwd=folder, check=True)
    run = subprocess.run([java, "-cp", ".", "Reference"], cwd=folder, capture_output=True, check=True)
    check(not run.stdout.strip() and not run.stderr.strip(), (run.stdout, run.stderr))
    subprocess.run([sys.executable, "-I", "-B", "-c", r"""
import os, sys, csv
sys.path[:0] = [os.path.abspath('lift.whl'),os.getcwd()]
os.environ['INTOGEN_DATASETS'] = os.getcwd()
import mutpanning_muts, mutpanning_samples
for module, name in [(mutpanning_muts,'source.maf'),(mutpanning_samples,'source.samples')]:
    with open(name,'w',newline='',encoding='utf8') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(module.HEADER)
        writer.writerows(module.parse('TEST.parsed.tsv'))
"""], cwd=folder, check=True)
    return {
        "prepare/mutations.maf": "source.maf",
        "prepare/samples.tsv": "source.samples",
        "standard/masked.tsv": "PostSignFilter/MaskedPositions/MaskedPositionsTEST.txt",
        "uniform/masked.tsv": "PostSignFilter/MaskedPositions/MaskedPositionsUniformTEST.txt",
        "standard/mutpanning.tsv": "SignificanceFiltered/SignificanceTEST.txt",
        "uniform/mutpanning.tsv": "SignificanceFiltered/SignificanceUniformTEST.txt",
    }


def canonical(path, samples):
    lines = path.read_text(encoding="utf-8").splitlines()
    if samples:
        rows = [line.split("\t") for line in lines[1:]]
        check(sorted(int(r[0]) for r in rows) == list(range(len(rows))), "Noncontiguous sample IDs")
        return lines[:1] + sorted("\t".join(r[1:]) for r in rows)
    return lines


def boundaries(folder, java, jar):
    """Exercise truncated alignments and mismatches on either side of the cutoff."""
    extra = folder / "boundaries"
    post = extra / "PostSignFilter"
    raw = extra / "SignificanceRaw/SignificanceTEST.txt"
    seq = "ACGT" * 12 + "TTA"
    records, alignments, genes = [], ["--------"], []
    for strand in ("+", "-"):
        for length in (23, 24, 25, 26, 35, 50, 51):
            for start in sorted({0, (51 - length) // 2, 51 - length}):
                end = start + length
                dna = seq[start:end]
                if strand == "-":
                    dna = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                for change in (-1, 0, 1, length // 2, length - 1):
                    n = len(records) + 1
                    name = f"TEST_:G{n}_alt_1;-25,25;4;1,{n},0"
                    records.append(f">{name}\n{seq}\n")
                    target = dna
                    if change >= 0:
                        base = "G" if dna[change] == "T" else "T"
                        target = dna[:change] + base + dna[change+1:]
                    mismatch = int(change >= 0)
                    qstart = start if strand == "+" else 51 - end
                    alignments.append(f"{length-mismatch}\t{mismatch}\t0\t0\t0\t0\t0\t0\t{strand}\t{name}"
                                      f"\t51\t{start}\t{end}\tchr1\t500\t0\t{length}\t1\t{length},"
                                      f"\t{qstart},\t0,\t{dna},\t{target},")
                    genes.append(f"G{n}\t100\t30\t{4+n%5}\t1\t0.1\t0.25\t0.02\t0.05\n")
    write(post / "Query.fa", "".join(records))
    write(post / "OutputBLAT.txt", "\n".join(alignments) + "\n")
    header = (folder / "SignificanceRaw/SignificanceTEST.txt").read_text().splitlines()[0]
    write(raw, header + "\n" + "".join(genes))
    for path in (folder / "SignificanceFilter").iterdir():
        write(extra / "SignificanceFilter" / path.name, path.read_text())
    original = subprocess.run([java, "-cp", "..", "Reference"], cwd=extra, capture_output=True, check=True)
    check(not original.stdout.strip() and not original.stderr.strip(), original)
    subprocess.run([java, "-jar", jar, "intogen", "mutpanning-filter", "--out", "native",
                    "--filter-dir", "SignificanceFilter", "--raw", str(raw), "--query", "PostSignFilter/Query.fa",
                    "--pslx", "PostSignFilter/OutputBLAT.txt", "--cohort", "TEST"], cwd=extra, check=True,
                   stdout=subprocess.PIPE)
    for name, path in [("masked.tsv", post / "MaskedPositions/MaskedPositionsTEST.txt"),
                       ("mutpanning.tsv", extra / "SignificanceFiltered/SignificanceTEST.txt")]:
        check(canonical(extra / "native" / name, False) == canonical(path, False), name)
    masked = len(canonical(extra / "native/masked.tsv", False))
    check(0 < masked < len(records), masked)
    return dict(queries=len(records), masked=masked, unmasked=len(records)-masked)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--javac", default="javac")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--upstream", action="store_true")
    args = parser.parse_args()
    folder = args.work.resolve()
    folder.mkdir(parents=True, exist_ok=False)
    fixtures(folder)
    source = upstream(folder, args.java, args.javac) if args.upstream else {}
    exits = {}

    def run(case, op, *options, code=0):
        cmd = [args.java, "-jar", str(args.jar.resolve()), "intogen", "mutpanning-" + op,
               *options, "--out", case]
        result = subprocess.run(cmd, cwd=folder, capture_output=True, text=True)
        check(result.returncode == code, (cmd, result.stdout, result.stderr))
        dest = folder / case
        check(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code, case)
        if code:
            check(("FAIL2" if code == 2 else "SKIP3") in result.stderr, case)
            check({p.name for p in dest.iterdir()} == {"manifest.yaml", "analysis-status.json", "WARNINGS.md"}, case)
        exits[case] = code

    run("prepare", "prepare", "--vep", "TEST.parsed.tsv", "--chain", "liftover/hg38ToHg19.over.chain.gz")
    std = ["--raw", "SignificanceRaw/SignificanceTEST.txt", "--filter-dir", "SignificanceFilter"]
    alignment = ["--query", "PostSignFilter/Query.fa", "--pslx", "PostSignFilter/OutputBLAT.txt", "--cohort", "TEST"]
    run("standard", "filter", *std, *alignment)
    run("uniform", "filter", "--raw", "SignificanceRaw/SignificanceUniformTEST.txt", *std[2:],
        *alignment, "--uniform", "true")
    run("reuse", "filter", *std, "--masked", "standard/masked.tsv")
    run("missing", "filter", *std, code=3)
    run("invalid", "filter", *std, *alignment, "--masked", "standard/masked.tsv", code=2)
    for name in ["mutpanning.tsv", "filter-audit.tsv"]:
        check((folder / "standard" / name).read_bytes() == (folder / "reuse" / name).read_bytes(), name)
    for name, other in source.items():
        samples = name.endswith("samples.tsv")
        check(canonical(folder / name, samples) == canonical(folder / other, samples), name)
    digests = {}
    for pattern in ("prepare/*.maf", "prepare/*.tsv", "standard/*.tsv", "uniform/*.tsv"):
        for path in sorted(folder.glob(pattern)):
            digests[path.relative_to(folder).as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()
    check(digests == EXPECTED, digests)
    if source:
        counts = boundaries(folder, args.java, str(args.jar.resolve()))
        check(counts == dict(queries=180, masked=66, unmasked=114), counts)
        write(folder / "boundaries.json", json.dumps(counts, indent=2) + "\n")
    report = dict(upstream=bool(source), matched=list(source), hashes=digests, exits=exits)
    write(folder / "report.json", json.dumps(report, indent=2) + "\n")
    print("PASS", len(source), "upstream tables,", len(digests), "output hashes,", len(exits), "exit codes")


EXPECTED = {
    "prepare/mutations.maf": "f07b5da72ac7ce405ea3e26dd3b4a4e3185e27d837c6980780ad3444aeae4c54",
    "prepare/samples.tsv": "a0e8a027dfac53ef8da76cc2da4e985ba4aaa6abc599a1bcda7ea2e91cef40a5",
    "standard/filter-audit.tsv": "267230aa77d5d014544687c4469eb325ecc1cd30564478464cc0f440214a588c",
    "standard/masked.tsv": "569e37c621339d215caa0ec7a2bec67fd34c7296d0d33a0b1a264ef12557296e",
    "standard/mutpanning.tsv": "ff06090530f0015af9bb1b897b73ae1ce416f14889bac305c08402ccf579f5a4",
    "uniform/filter-audit.tsv": "d761269d4119bd131d402b86b6398f42c6042da4f1c126c9ad9060533c25c518",
    "uniform/masked.tsv": "3b9abcb260c172e3cf8bcdc17dc35f885b48e551bc755be88c67cee7fdd48685",
    "uniform/mutpanning.tsv": "5bfedad543560e4e7a016a9c1ba5e3a77bab6984958d7695e632f6c1439fe6a4"
}


if __name__ == "__main__":
    main()
