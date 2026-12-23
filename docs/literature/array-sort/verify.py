# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the R047 array sort and index against VCFtools 0.1.16 and optional HTSlib."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

SORT_SHA256 = "0ec86e0ee3c07cc5c45abcd702ce916d0412b4a7cb53b5beeec438cb63b9e000"
LIFT = Path(__file__).resolve().parents[1] / "array-liftover/RESULTS.json"
FILES = [f"chr{x}.vcf" for x in [*range(1, 23), "X", "Y", "M"]]


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def program(name):
    path = shutil.which(os.fspath(name))
    if path is None:
        raise FileNotFoundError(name)
    return Path(path).resolve()


def run(args, env, data=None):
    result = subprocess.run(args, env=env, input=data, capture_output=True, timeout=1800)
    if result.returncode == 3:
        raise FileNotFoundError(result.stderr[-500:].decode(errors="replace"))
    check(result.returncode == 0, (Path(args[0]).name, result.returncode, result.stderr[-500:]))
    return result


def digest(rows):
    return {"rows": len(rows), "sha256": sha(b"".join(row + b"\n" for row in rows))}


def source(path, pin):
    raw = path.read_bytes()
    lines = raw.splitlines()
    rows = [line for line in lines if not line.startswith(b"#")]
    check(digest(rows) == pin["mapped"], f"Wrong lifted records in {path.name}")
    header = lines[:len(lines) - len(rows)]
    check(header and header[-1].startswith(b"#CHROM\t") and lines[len(header):] == rows,
          f"Check VCF header in {path.name}")
    return raw, header, rows


def check_htslib(a, env, java, expected, contigs):
    # Compare each TBI against a complete sequential scan of the sorted Perl output.
    external = a.work / "upstream" / java.name
    external.write_bytes(run([a.bgzip, "-c"], env, expected).stdout)
    run([a.tabix, "-p", "vcf", external], env)
    for artifact in (java, external):
        names = run([a.tabix, "-l", artifact], env).stdout.splitlines()
        check(names == list(contigs), f"Unexpected contig list for {artifact}")
        for chrom, rows in contigs.items():
            found = run([a.tabix, artifact, chrom.decode("ascii")], env).stdout.splitlines()
            check(found == rows, f"Incorrect tabix retrieval for {artifact} {chrom!r}")
    return 2 * len(contigs)


def compare(a, env, name, pin):
    raw, header, original = source(a.input / name, pin)
    # The Perl program receives the VCF through stdin, never a shell-interpreted filename.
    result = run([a.perl, a.vcf_sort.resolve().as_posix(), "-c"], env, raw)
    check(result.stderr.splitlines() == [b"sort -k1,1V -k2,2n"], "Unexpected VCFtools sort command")
    expected = result.stdout
    lines = expected.splitlines()
    ordered = lines[len(header):]
    check(lines[:len(header)] == header and Counter(ordered) == Counter(original),
          f"Perl changed headers or record content for {name}")
    java = a.work / "java" / (name + ".gz")
    tbi = java.with_name(java.name + ".tbi")
    check(java.is_file() and tbi.is_file() and tbi.stat().st_size > 0, f"Incomplete pair for {name}")
    with gzip.open(java, "rb") as stream:
        check(stream.read() == expected, f"Decompressed Java bytes differ from VCFtools for {name}")

    contigs = {}
    positions = Counter()
    previous = None
    for row in ordered:
        chrom, pos, _ = row.split(b"\t", 2)
        key = chrom, int(pos)
        if previous and previous[0] == chrom:
            check(previous[1] <= key[1], f"Unsorted position in {name}")
            if previous[:2] == key:
                check(previous[2] <= row, f"Wrong whole-line tie order in {name}")
        else:
            check(chrom not in contigs, f"Repeated contig block in {name}")
            contigs[chrom] = []
        contigs[chrom].append(row)
        positions[key] += 1
        previous = (*key, row)

    queries = check_htslib(a, env, java, expected, contigs) if a.bgzip else 0
    return dict(sha256=sha(expected), records_sha256=digest(ordered)["sha256"], records=len(ordered),
                ties=len(ordered) - len(positions), tied_sites=sum(n > 1 for n in positions.values()),
                changed=sum(x != y for x, y in zip(original, ordered)), contigs=len(contigs),
                htslib_queries=queries)


def main(a):
    check(bool(a.bgzip) == bool(a.tabix), "Supply --bgzip and --tabix together")
    check(sha(a.vcf_sort.read_bytes()) == SORT_SHA256, "Restore the original VCFtools 0.1.16 vcf-sort")
    sorter = program(a.sort)
    check(sorter.name.lower() in {"sort", "sort.exe"}, "Supply the GNU sort executable")
    env = dict(os.environ, LC_ALL="C", LANG="C", PATH=str(sorter.parent) + os.pathsep + os.environ["PATH"])
    version = run([sorter, "--version"], env).stdout.splitlines()
    check(version and b"GNU coreutils" in version[0], "Expected GNU sort with version ordering")
    pins = json.loads(LIFT.read_text(encoding="utf8"))["records"]
    check(set(pins) == set(FILES) == {p.name for p in a.input.glob("*.vcf")}, "Check the 25 lifted VCFs")
    for name in FILES:
        source(a.input / name, pins[name])

    a.work.mkdir()
    env.update(TMPDIR=str(a.work.resolve()), TMP=str(a.work.resolve()), TEMP=str(a.work.resolve()))
    if a.bgzip:
        (a.work / "upstream").mkdir()
    dest = a.work / "java"
    run([a.java, "-jar", a.jar, "ukb-array-index", "--input", a.input,
         "--sort", "vcftools", "--memory-mb", "1", "--out", dest, "--no-log", "--no-config"], env)
    for suffix in (".gz", ".gz.tbi"):
        check({p.name for p in dest.glob("*.vcf" + suffix)} == {name + suffix for name in FILES},
              "Check indexed VCF roster")
    files = {name: compare(a, env, name, pins[name]) for name in FILES}
    totals = {key: sum(r[key] for r in files.values())
              for key in ("records", "ties", "tied_sites", "changed", "htslib_queries")}
    check(totals["records"] == 802119, "Unexpected total after array liftover")
    return dict(files=files, **totals, vcf_sort_sha256=SORT_SHA256, sort_version=version[0].decode("ascii"),
                sort_sha256=sha(sorter.read_bytes()), locale="C", htslib_contig_lists=50 if a.bgzip else 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java", "jar", "input", "work", "perl", "vcf-sort", "sort", "bgzip", "tabix"):
        parser.add_argument("--" + arg, type=Path, required=arg not in ("bgzip", "tabix"))
    try:
        print(json.dumps(main(parser.parse_args()), sort_keys=True, separators=(",", ":")))
    except FileNotFoundError as error:
        print("SKIP3. Restore the missing file or tool.", error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        print("FAIL2. Check the lifted inputs, tool versions and new work directory.", error, file=sys.stderr)
        sys.exit(2)
