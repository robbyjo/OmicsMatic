"""Offline Linux reference builder. Requires g++, BamTools development headers and samtools."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess

COMMIT = "48c2ebcf2694a8396d96b3502a5188b9075ddba6"
PINS = {
    "config.h": "15bcadbef55f9bc52def13360ecaa3c6fd5aaddeb6dd9b22145175a3cac37eeb",
    "telseq.cpp": "53f4665bd111bf4c4bb5851826a58e2eb9665e261faa4df69884a99ec76e35aa",
    "telseq.h": "eb12710d6667d9482c7387cd27b9e7011e139bf6539e6de69a288a87bce2622d",
    "Util.cpp": "ac8708468e2c47f8d93204cb5bb05ebe3dc8e0a283d2288c49d5ccb70544c8c7",
    "Util.h": "44ea7ba966dcddbe8264969621649beffd38a2e1c86e64f1cceff1ebd59662bb",
    "Timer.h": "dd79a7dedbe6fa9f4e18da5217d1c75749722dc6747920b465833e0aedf49555",
    "prettyprint.h": "326267da41069ca49298a07526245ac6094296f4a220fbbf463d68549a243bdf",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fixture(groups, records):
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr1\tLN:248956422"]
    for rg, sm, lb in groups:
        lines.append(f"@RG\tID:{rg}\tSM:{sm}" + (f"\tLB:{lb}" if lb else ""))
    for i, (tag, flag, seq) in enumerate(records):
        pos = "*\t0\t0\t*" if flag & 4 else f"chr1\t{100+i}\t0\t{len(seq)}M"
        rg = "" if tag is None else f"\tRG:Z:{tag}"
        lines.append(f"read{i}\t{flag}\t{pos}\t*\t0\t0\t{seq}\t*{rg}")
    return ("\n".join(lines) + "\n").encode()


def cases():
    f, r = "TTAGGG", "CCCTAA"

    def gc(n):
        return "G"*n + "A"*(150-n)

    groups = [("B", "S2", None), ("A2", "S1", "L2"), ("A1", "S1", "L1"),
              ("Z", "S3", None), ("C", "S4", "L3")]
    records = [("A1", 4, f*25), ("A1", 1024, r*25), ("A1", 256, f*10 + "A"*90),
               ("A1", 512, r*9 + "A"*96), ("A1", 2048, f*6 + r*6 + "A"*78),
               ("A1", 0, f*26), ("A1", 4, "N"*150), ("A2", 0, gc(75)),
               ("B", 0, gc(25)), ("B", 0, f*10 + "A"*90),
               ("C", 0, f*25), ("C", 0, r*25), (None, 4, f*25)]
    records += [("A1", 0, gc(i)) for i in range(59, 90)]
    records += [("A1", 0, "G"*73 + "N"*77), ("C", 4, gc(75))]
    yield "groups", 150, 10, fixture(groups, records)
    yield "untagged", 100, 7, fixture([], [
        (None, 4, f*7 + "G"*29 + "A"*29), (None, 4, "G"*50+"A"*50),
        (None, 0, r*9+"G"*23+"A"*23), (None, 1024, f*16+"AAAA")])
    yield "range", 150, 10, fixture([("D", "S5", "L4")],
                                     [("D", 4, gc(75))] + [("D", 4, f*10+"A"*90)]*140)
    yield "empty", 150, 10, fixture([("E", "S6", "L5")], [])
    yield "empty_unknown", 150, 10, fixture([], [])
    yield "missing", 150, 10, fixture([("F", "S7", "L6")],
        [("F", 0, f*25), ("alien", 4, r*25), ("F", 4, gc(75)), (None, 4, f*25)])
    yield "unassigned", 150, 10, fixture([], [("X", 0, f*25), ("Y", 4, r*25)])
    yield "merge", 150, 10, fixture([("H", "S9", "L9"), ("G", "S9", "L8")], [
        ("G", 0, gc(75)), ("G", 1024, f*25), ("H", 4, gc(75)), ("H", 4, gc(75)),
        ("H", 4, gc(75)), ("H", 4, r*25)])
    yield "ignore", 150, 10, fixture([("H", "S9", "L9"), ("G", "S9", "L8")], [
        ("G", 0, gc(75)), ("G", 1024, f*25), ("H", 4, gc(75)), ("H", 4, gc(75)),
        ("H", 4, gc(75)), ("H", 4, r*25), (None, 4, r*25)])


def generate(source, work):
    work.mkdir(parents=True)
    for name, expected in PINS.items():
        if digest((source / name).read_bytes()) != expected:
            raise ValueError("Expected unmodified " + name)

    def run(argv, data=None):
        p = subprocess.run(argv, cwd=work, input=data, capture_output=True, timeout=120)
        if p.returncode:
            raise RuntimeError((argv, p.returncode, p.stderr[-1400:]))
        return p.stdout

    run(["g++", "-std=c++11", "-O2", "-I", source, "-I/usr/include/bamtools",
         source / "telseq.cpp", source / "Util.cpp", "-lbamtools", "-lz", "-o", "telseq"])
    banner = run(["./telseq", "--version"]).decode().splitlines()[0]
    if banner != "TelSeq Version 0.0.1":
        raise ValueError("Unexpected banner " + banner)
    results = {}
    for name, length, cutoff, text in cases():
        bam = run(["samtools", "view", "--no-PG", "-b", "-"], text)
        (work / "case.bam").write_bytes(bam)
        flags = {"merge": ["-m"], "ignore": ["-u"]}.get(name, [])
        run(["./telseq", *flags, "-r", str(length), "-k", str(cutoff), "-o", "estimate.tsv", "case.bam"])
        table = (work / "estimate.tsv").read_text()
        (work / "estimate.tsv").unlink()
        results[name] = dict(sam_sha256=digest(text), bam_sha256=digest(bam),
                             bam=base64.b64encode(bam).decode(), table=table)
    return dict(commit=COMMIT, banner=banner, source_sha256=PINS, cases=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "work", "receipt"):
        parser.add_argument("--" + arg, required=True, type=Path)
    opts = parser.parse_args()
    output = generate(opts.source.resolve(), opts.work.resolve())
    with opts.receipt.open("x", encoding="utf-8") as stream:
        json.dump(output, stream, sort_keys=True)
        stream.write("\n")
