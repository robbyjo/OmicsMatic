# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare all intron attributes, using a one-contig working set in the legacy program."""
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import sys
import tempfile


def signature(rows):
    return dict(introns=len(rows), classes=dict(Counter(v[1] for v in rows.values())),
                sha256=hashlib.sha256("".join(f"{k}\t{a}\t{t}\n" for k, (a, t) in sorted(rows.items())).encode()).hexdigest())


def original(source, gtf, work):
    if hashlib.sha256(gtf.read_bytes()).hexdigest() != "9e8643982742980f81277865b5a1d543a02fa2bfe889acffaf797436950d9ebe":
        raise ValueError("Expected Homo_sapiens.GRCh38.87.gtf.gz")
    work.mkdir()
    if any(c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789./_-" for c in str(work)):
        raise ValueError("Use a shell-safe absolute output path")
    files = {}
    with gzip.open(gtf, "rt") as data:
        try:
            for line in data:
                if line.startswith("#"):
                    continue
                fields = line.split("\t", 3)
                if fields[2] != "exon":
                    continue
                chrom = fields[0]
                if chrom not in files:
                    files[chrom] = (work / f"c{len(files)}.gtf").open("x")
                files[chrom].write(line)
        finally:
            for out in files.values():
                out.close()
    result = {}
    for chrom, path in files.items():
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            folder = Path(tmp)
            (folder / "input.gtf").hardlink_to(Path(path.name))
            p = subprocess.run(["python", source / "SIRI/gtf2intron_gtf.py", "--gtf", folder / "input.gtf",
                                "--strand", "unstrand"], capture_output=True, text=True, check=True)
            if p.stderr.strip():
                raise RuntimeError(p.stderr[:350])
            rows = {}
            with (folder / "Intron_Annotated_input.gtf").open() as annotated, (folder / "Intron_attri_input.gtf").open() as attrs:
                for a, b in zip(annotated, attrs, strict=True):
                    f = b.split("\t")
                    assert chrom == f[0] and a.split("\t")[:8] == f[:8]
                    key = f"{chrom}_{f[3]}_{f[4]}_unstrand"
                    tag = ("E" if 'clean "false"' in b else "") + ("I" if 'clean_simple "false"' in b else "")
                    ir = 'annotated_IR "true"' in a or rows.get(key, ("",))[0] == "true"
                    rows[key] = (str(ir).lower(), tag or "U")
            if rows:
                result[chrom] = signature(rows)
                print(chrom, len(rows), flush=True)
    (work / "annotations.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")


def check(native, control):
    tables = defaultdict(dict)
    with native.open() as rows:
        next(rows)
        for row in rows:
            f = row.split("\t")
            assert f[0] not in tables[f[3]]
            tables[f[3]][f[0]] = (f[6], f[7])
    observed = {k: signature(v) for k, v in tables.items()}
    expected = json.loads(control.read_text())
    assert expected == observed, sorted(k for k in set(expected) | set(observed) if expected.get(k) != observed.get(k))
    u = {k: v["classes"].get("U", 0) for k, v in observed.items()}
    print(sum(map(len, tables.values())), sum(u.values()), sum(u[str(i)] for i in range(1, 23)), u["X"], u["Y"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1] == "original":
        original(*(Path(s).resolve() for s in sys.argv[2:]))
    elif sys.argv[1] == "check":
        check(*map(Path, sys.argv[2:]))
    else:
        raise ValueError("Use original or check")
