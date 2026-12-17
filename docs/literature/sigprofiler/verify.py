"""Check both original SigProfiler engines and the Java amplicon join. Use Python 3.11+ with openpyxl."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess

import openpyxl


def verify(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header.split())
        w.writerows(rows)


def fixture(mat, base):
    directory=mat/"references/chromosomes/tsb/GRCh37"
    beds=mat/"references/chromosomes/tsb_BED/GRCh37"
    directory.mkdir(parents=True,exist_ok=True)
    beds.mkdir(parents=True,exist_ok=True)
    with (base/"burden.tsv").open("w") as f:
        print("chrom\tcontext\tcount", file=f)
        for c in ("1","2"):
            size=2000000
            content=bytearray()
            with (beds/(c+"_BED_TSB.txt")).open("x") as interval:
                print("chrom\tstart\tend\tstrand",file=interval)
                for i,kind in enumerate("NTUB"):
                    print(c,i*size,(i+1)*size,i,sep="\t",file=interval)
                    content.extend(bytes([4*i+x for x in (0,0,1,0,0)])*(size//5))
                    print(c,kind+":AA[C>A]AA",18,sep="\t",file=f)
            with (directory/(c+".txt")).open("xb") as stream:
                stream.write(content+bytes([16]))



def isolate(base, runtime):
    import shutil
    d=base/"isolated"
    subprocess.run([runtime,"-I","-B","-m","venv","--without-pip",d],check=True)
    py=d/("Scripts/python.exe" if os.name=="nt" else "bin/python")
    def pure(exe):
        return Path(subprocess.check_output([exe,"-I","-B","-c","import sysconfig;print(sysconfig.get_path('purelib'))"],text=True).strip())
    src=pure(runtime)
    dst=pure(py)
    (dst/"shared.pth").write_text(str(src)+"\n",encoding="utf8")
    m="SigProfilerMatrixGenerator"
    shutil.copytree(src/m,dst/m,ignore=shutil.ignore_patterns("references","__pycache__"))
    fixture(dst/m,base)
    return py



def observed(path):
    with path.open("w") as f:
        print("chrom\tpos\tref\talt\tvaf",file=f)
        for c in ("1","2"):
            for j in range(4):
                for i in range(18):
                    pos=2000000*j+50003+5*i if i<9 else 2000000*j+100003+87615*i
                    print(c,pos,"C","A",0.35 if i<6 else 0.65,sep="\t",file=f)



def check_engines(base, runtime, run):
    py = isolate(base, runtime)
    observed(base / "observed.tsv")
    common = ["--assembly", "GRCh37", "--python", py]
    burden = ["--burden", base / "burden.tsv"]
    sim = run("simulated", 0, "simulate", *common, *burden)
    null = read(sim / "null.tsv")
    verify(len(null) == 14400 and all(r["assembly"] == "GRCh37" for r in null), "null rows")
    verify(len(read(sim / "references.tsv")) == 4, "two files per chromosome")
    # Compare every simulated coordinate and substitution to the direct 1.1.4 engine run.
    header = ["simulation", "chrom", "pos", "ref", "alt"]
    data = io.StringIO(newline="")
    w = csv.DictWriter(data, fieldnames=header, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(null)
    fingerprint = hashlib.sha256(data.getvalue().encode()).hexdigest()
    verify(fingerprint == "99a6e3bd005dea7c4d93c78b478488b7d88f670c827ba601959e0ce39c7ba6b7", fingerprint)
    case = ["--observed", base / "observed.tsv", "--null", sim / "null.tsv"]
    result = run("clustered", 0, "clusters", *common, *case)
    verify(read(result / "cutoffs.tsv") == [{"region_end": "global", "cutoff": "3760"}], "cutoff")
    path = result / "calls.tsv"
    calls = read(path)
    classified = Counter(r["class"] for r in calls)
    verify(classified == {"2": 42, "1c": 21, "unclassified": 9, "outside": 72}, classified)
    verify(Counter(r["group"] for r in calls if r["class"] == "2") == {str(i): 6 for i in range(1, 8)},
           "class 2 groups")
    actual = hashlib.sha256(path.read_text().encode()).hexdigest()
    verify(actual == "4d5c15ba33f15c3589c41ff71d64229c821c7d9e5702caaf92ddee6c4559e228", actual)
    warning = (result / "WARNINGS.md").read_text()
    verify("9 clustered calls" in warning and "simulated sample" in warning, "release caveats")
    run("no-python", 3, "simulate", "--assembly", "GRCh37", *burden)
    run("no-reference", 3, "simulate", "--assembly", "GRCh38", "--python", py, *burden)
    bad = base / "bad.tsv"
    bad.write_text("chrom\tcontext\tcount\n1\tN:AA[C>C]AA\t5\n")
    run("bad-context", 2, "simulate", *common, "--burden", bad)
    wrong = base / "wrong.tsv"
    wrong.write_text((sim / "null.tsv").read_text().replace("GRCh37", "GRCh38", 1))
    run("mixed-assembly", 2, "clusters", *common, *case[:2], "--null", wrong)
    return dict(simulated=len(null), null_sha256=fingerprint, calls_sha256=actual,
                counts=classified, global_cutoff=3760, class2_groups=7)


def intervals(base, book, run):
    verify(digest(book) == "8c6a883bbeebcb9c387ef40e6f37b10aa2afe88a61ec77d5ecb857f9821585b7", "workbook")
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    try:
        data = list(wb.worksheets[0].values)[2:]
    finally:
        wb.close()
    eligible = [r for r in data if r[5] in ("ecDNA", "ChrAmp")]
    counts = Counter(r[5] for r in eligible)
    verify(len(data) == 4509 and counts == {"ecDNA": 701, "ChrAmp": 2384}, counts)
    amplicons, events, regions = [], defaultdict(list), {}
    total = zero = 0
    for i, r in enumerate(eligible, 1):
        sample, amp = r[0] + "|" + r[1], str(r[2])
        segments = []
        for region in r[3].split(","):
            c, bounds = region.split(":")
            a, b = map(int, bounds.split("-"))
            verify(0 <= a <= b, bounds)
            segments.append((c, a, b))
        total += len(segments)
        zero += sum(a == 0 for _, a, b in segments)
        if any(a == 0 for _, a, b in segments):
            continue  # No assumed coordinate conversion. Drop the entire amplicon.
        amplicons.append((sample, amp, r[3], r[5]))
        regions[sample, amp] = segments
        # Synthetic group anchored at the first interval. Deliberately span both endpoints.
        c, a, b = segments[0]
        events[sample].append((str(i), c, a, b))
    verify((total, zero, len(regions)) == (8568, 10, len(amplicons)), "interval coverage")
    calls = [(s, c, pos, "2", group) for s in events for group, c, a, b in events[s] for pos in {a, b}]
    write(base / "amplicons.tsv", "sample amplicon intervals category", amplicons)
    write(base / "test-calls.tsv", "sample chrom pos class group", calls)
    res = run("overlaps", 0, "overlap", "--amplicons", base / "amplicons.tsv", "--calls", base / "test-calls.tsv")
    links, rates = read(res / "overlaps.tsv"), read(res / "rates.tsv")
    verify(len(rates) == len(regions), "missing rates")
    expected = set()
    for row, (s, amp, _, category) in zip(rates, amplicons):
        verify((row["sample"], row["amplicon"], row["category"]) == (s, amp, category), "amplicon order")
        parts = regions[s, amp]
        hits = {g for g, c, a, b in events[s] if any(c == d and max(a, u) <= min(b, v) for d, u, v in parts)}
        expected.update((s, amp, g) for g in hits)
        verify((int(row["events"]), int(row["intervals"])) == (len(hits), len(parts)), "counts")
        rate = len(hits) / len(parts)
        verify(abs(float(row["per_interval"]) - rate) < 1e-12, "rate")
        verify(abs(float(row["log10_one_plus_rate"]) - math.log10(1 + rate)) < 1e-12, "log rate")
    verify(len(links) == len(expected) and {(r["sample"], r["amplicon"], r["group"]) for r in links} == expected,
           "distinct links")
    return dict(workbook_sha256=digest(book), raw_rows=len(data), categories=counts, raw_intervals=total,
                zero_starts=zero, excluded_amplicons=len(eligible)-len(regions), checked_amplicons=len(regions),
                checked_intervals=sum(map(len, regions.values())), synthetic_event_links=len(links))


def main():
    parser = argparse.ArgumentParser()
    for field in ("work", "java", "jar", "python", "source", "receipt"):
        parser.add_argument("--" + field, type=Path, required=True)
    opt = parser.parse_args()
    base = opt.work.resolve()
    base.mkdir()
    jar = opt.jar.resolve()
    codes = {}

    def run(name, expected, *args):
        out = base / name
        p = subprocess.run([opt.java.resolve(), "-jar", jar, "sigprofiler", *args,
                            "--out", out, "--no-log", "--no-config"], cwd=base, capture_output=True, timeout=400)
        verify(p.returncode == expected, (name, p.returncode, p.stderr[-500:]))
        verify(json.loads((out / "analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            verify(not list(out.glob("*.tsv")), "partial output")
            verify(("SKIP3" if expected == 3 else "FAIL2") in (out / "WARNINGS.md").read_text(), name)
        codes[name] = expected
        return out

    report = dict(jar_sha256=digest(jar), synthetic=check_engines(base, opt.python.resolve(), run),
                  public_intervals=intervals(base, opt.source / "r005.xlsx", run), exit_checks=codes)
    with opt.receipt.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
