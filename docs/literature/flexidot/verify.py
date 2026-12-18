"""Compare packaged native mode 1 plots to FlexiDot 1.06 on synthetic data.

Run in a disposable offline environment. Supply a trusted Python 2.7 executable
or wrapper with all original dependencies already installed. No downloads.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import xml.etree.ElementTree as ET

ORIGINAL = "beeacedddcd68979ff34e35d12e713b8e3baa321c8a06eb77e37116705bbe6f2"

# Observe the original function's return values while running the whole script.
# No fixture code changes the calls, statistics, outputs or legacy program source.
OBSERVER = r"""
import sys, runpy, json
sys.argv = sys.argv[1:]
lines = []
def observe(frame,event,result):
    if event == 'return' and frame.f_code.co_name == 'find_match_pos_diag':
        coords = []
        for strand,x,y in [('+',result[0],result[1]),('-',result[2],result[3])]:
            for a,b in zip(x,y):
                coords.append([strand,int(a[0]),int(b[0]),int(a[-1]),int(b[-1])])
        lines.append(sorted(coords))
sys.setprofile(observe)
try:
    runpy.run_path(sys.argv[0],run_name='__main__')
finally:
    sys.setprofile(None)
    with open('lines.json','w') as stream:
        json.dump(lines,stream)
"""


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def load(p):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(d, name, records):
    f = d / name
    with f.open("w", encoding="ascii", newline="\n") as out:
        for label, seq in records:
            out.write(">" + label + " example\n")
            for i in range(0, len(seq), 73):
                out.write(seq[i : i + 73] + "\n")
    return f


def original(a, d, records, word, first):
    d.mkdir()
    write(d, "input.fa", records)
    opts = ["-i", "input.fa", "-k", str(word), "-p", "1"]
    if first:
        opts += ["-O", "y"]
    env = dict(
        os.environ,
        MPLBACKEND="Agg",
        MPLCONFIGDIR=str(d / "mpl"),
        PYTHONDONTWRITEBYTECODE="1",
    )
    p = subprocess.run(
        [a.legacy, "-B", "-c", OBSERVER, a.source, *opts],
        cwd=d,
        capture_output=True,
        env=env,
        stdin=subprocess.DEVNULL,
        timeout=300,
    )
    assert p.returncode == 0 and list(d.glob("*Pairdotplot*.png")), (
        d.name,
        p.stdout[-500:],
        p.stderr[-700:],
    )
    (f,) = d.glob("*lcs_data_file*.txt")
    with f.open() as fp:
        table = list(csv.reader(fp, delimiter="\t"))
    assert table[0][:5] == ["#title1", "title2", "len_seq1", "len_seq2", "len_lcs_for"]
    lines = json.loads((d / "lines.json").read_text())
    assert len(lines) == len(table) - 1 > 0
    return list(zip(table[1:], lines))


def check_plot(svg, coords, xsize, ysize, study):
    root = ET.parse(svg).getroot()
    features = []
    for node in root.iter():
        v = node.attrib
        if "data-strand" not in v:
            continue
        pts = [int(v["data-" + k]) for k in ["x1", "y1", "x2", "y2"]]
        features.append([v["data-strand"], *pts])
        for i, (x, y) in enumerate([pts[:2], pts[2:]], 1):
            px = 164 + 708 * x / (xsize + 1)
            py = 834 - 708 * y / (ysize + 1) if study else 126 + 708 * y / (ysize + 1)
            assert abs(float(v.get("cx") or v["x" + str(i)]) - px) < 0.002
            assert abs(float(v.get("cy") or v["y" + str(i)]) - py) < 0.002
    assert sorted(features) == coords
    assert [v[0] for v in features] == sorted([v[0] for v in features], reverse=True)


def compare(a, d, case, records, word, first=False, ref=False):
    d = d / case
    d.mkdir()
    expected = []
    if ref:
        for i, read in enumerate(records[1:]):
            expected.extend(
                original(a, d / ("src" + str(i)), [read, records[0]], word, False)
            )
        opts = [
            "--reference",
            write(d, "locus.fa", records[:1]),
            "--reads",
            write(d, "reads.fa", records[1:]),
        ]
    else:
        expected = original(a, d / "src", records, word, first)
        opts = ["--fasta", write(d, "all.fa", records)]
        if first:
            opts += ["--first-only", "true"]
    if word != 50:
        opts += ["--word-size", str(word)]
    inputs = {p.name: sha(p) for p in d.glob("*.fa")}
    run = subprocess.run(
        [
            a.java,
            "-jar",
            a.jar,
            "flexidot",
            "pair",
            *opts,
            "--out",
            "native",
            "--no-config",
        ],
        cwd=d,
        capture_output=True,
        timeout=240,
    )
    assert run.returncode == 0, (case, run.stderr[-500:])
    assert inputs == {p.name: sha(p) for p in d.glob("*.fa")}
    dest = d / "native"
    pairs = load(dest / "pairs.tsv")
    segments = load(dest / "segments.tsv")
    assert len(pairs) == len(expected) == len(list((dest / "plots").glob("*.svg")))
    seen = 0
    for entry, (row, coords) in zip(pairs, expected):
        fields = [
            "x_id",
            "y_id",
            "x_length",
            "y_length",
            "forward_lcs",
            "forward_pct_min",
            "reverse_lcs",
            "reverse_pct_min",
        ]
        for j, key in enumerate(fields):
            val = entry[key]
            assert val == row[j] if j < 2 else float(val) == float(row[j]), (
                case,
                key,
                val,
                row,
            )
        actual = []
        for s in segments:
            if s["pair"] == entry["pair"]:
                pts = [int(s[k]) for k in ["x1", "y1", "x2", "y2"]]
                assert (
                    int(s["length"]) == pts[2] - pts[0] + 1 == abs(pts[3] - pts[1]) + 1
                )
                actual.append([s["strand"], *pts])
        assert sorted(actual) == coords, (case, entry["pair"], len(actual), len(coords))
        assert int(entry["segments"]) == len(actual)
        assert entry["status"] == ("completed" if coords else "NO_RESULT")
        check_plot(dest / entry["plot"], coords, int(row[2]), int(row[3]), ref)
        seen += len(coords)
    assert seen == len(segments)
    status = json.loads((dest / "analysis-status.json").read_text())["status"]
    assert status == ("completed" if seen else "NO_RESULT")
    return dict(
        pairs=len(pairs),
        segments=seen,
        status=status,
        input_sha256=inputs,
        stats_sha256=sha(dest / "pairs.tsv"),
        lines_sha256=sha(dest / "segments.tsv"),
        empty_pairs=sum(r["status"] == "NO_RESULT" for r in pairs),
    )


def verify(a, d):
    result = {}
    rng = random.Random(165)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    def rc(s):
        return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

    locus = dna(6015)
    first = (
        dna(6453)
        + locus[:1890]
        + rc(locus[1730:4790])
        + dna(1200)
        + locus[1500:]
        + dna(4496)
    )
    second = dna(8240) + rc(locus) + dna(8345)
    assert len(first) == 21614 and len(second) == 22600
    result["locus"] = compare(
        a,
        d,
        "locus",
        [("locus", locus), ("synthetic1", first), ("synthetic2", second)],
        50,
        ref=True,
    )

    def twins(name, seq):
        return [(name + "A", seq), (name + "B", seq.lower())]

    result["intervals"] = compare(
        a,
        d,
        "intervals",
        twins("touch", "A" * 26 + "N" * 48 + "C" * 26)
        + twins("gap", "A" * 26 + "N" * 49 + "C" * 26)
        + [("palindrome", "A" * 25 + "T" * 25), ("short", "A" * 49)],
        50,
    )
    result["repeats"] = compare(
        a,
        d,
        "repeats",
        [
            ("long", "A" * 52),
            ("mid", "A" * 51),
            ("rev", "T" * 52),
            ("pal", "A" * 25 + "T" * 25),
            ("pal2", "A" * 25 + "T" * 25),
        ],
        50,
    )
    result["ambiguity"] = compare(
        a,
        d,
        "ambiguity",
        twins("pass", "N" * 24 + "R" * 26)
        + twins("fail", "N" * 25 + "R" * 25)
        + [("rev", "Y" * 26 + "N" * 24), ("literal", "G" * 50)],
        50,
    )
    result["empty"] = compare(a, d, "empty", [("a", "A" * 100), ("b", "C" * 99)], 50)
    result["first_only"] = compare(
        a,
        d,
        "first_only",
        [
            ("example", "ACGT--ACAGTRYSWKMBDHVN"),
            ("lower", "gtacagtryswkmbdhvn"),
            ("reverse", "NBDHVKMWSRYACTGTACGT"),
            ("none", "NNNNNNNN"),
        ],
        4,
        first=True,
    )
    result["random"] = compare(a, d, "random", [(v, dna(350)) for v in "ZBASE"], 5)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["jar", "legacy", "source", "out"]:
        p.add_argument("--" + key, required=True, type=lambda s: Path(s).resolve())
    p.add_argument("--java", default="java")
    a = p.parse_args()
    if a.out.exists():
        p.error("Choose a new report file")
    if sha(a.source) != ORIGINAL:
        p.error("Expected the archived FlexiDot 1.06 script")
    with tempfile.TemporaryDirectory() as d:
        cases = verify(a, Path(d))
    with a.out.open("x") as output:
        json.dump(
            dict(jar_sha256=sha(a.jar), source_sha256=ORIGINAL, trials=cases),
            output,
            indent=2,
        )


if __name__ == "__main__":
    main()
