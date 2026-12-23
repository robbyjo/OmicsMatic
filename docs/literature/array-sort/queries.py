# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the R047 BGZF/TBI output independently with HTSlib and a sequential scan."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

from verify import FILES, check, check_htslib, digest, program, run, sha


def inspect(a):
    a.bgzip, a.tabix = program(a.bgzip), program(a.tabix)
    a.work.mkdir()
    (a.work / "upstream").mkdir()
    env = dict(os.environ, LC_ALL="C", TMPDIR=str(a.work.resolve()))
    report = dict(files={}, records=0, contig_lists=0, whole_contig_queries=0, region_queries=0)
    for path in (a.bgzip, a.tabix):
        key = path.stem
        report[key + "_sha256"] = sha(path.read_bytes())
        report[key + "_version"] = run([path, "--version"], env).stdout.splitlines()[0].decode()
    for name in FILES:
        data = a.input / (name + ".gz")
        index = data.with_name(data.name + ".tbi")
        check(index.is_file(), f"Restore the matching index for {name}")
        run([a.bgzip, "-t", data], env)
        raw = gzip.decompress(data.read_bytes())
        contigs = {}
        for row in raw.splitlines():
            if not row.startswith(b"#"):
                contigs.setdefault(row.split(b"\t", 1)[0], []).append(row)
        q = check_htslib(a, env, data, raw, contigs)
        report["contig_lists"] += 2
        report["whole_contig_queries"] += q
        targets = []
        n = 0
        for chrom, rows in contigs.items():
            # This reconstruction has literal REF spans, with no independent END field.
            sites = []
            for row in rows:
                fields = row.split(b"\t", 8)
                check(not any(f.startswith(b"END=") for f in fields[7].split(b";")), "Unexpected INFO/END")
                start = int(fields[1])
                sites.append((start, start + len(fields[3]) - 1, row))
            n += len(rows)
            first = sites[0][0]
            end = max(b for _, b, _ in sites)
            mid = sites[len(rows) // 2][0]
            windows = [(first, first), (max(1, mid - 1000), mid + 1000), (end, end), (end + 1, end + 1)]
            deletion = next(((a0, b) for a0, b, _ in sites if b > a0), None)
            if deletion:
                windows.append((deletion[1], deletion[1]))
            for lo, hi in windows:
                region = f"{chrom.decode('ascii')}:{lo}-{hi}"
                expected = [r for start, stop, r in sites if start <= hi and stop >= lo]
                for path in (data, a.work / "upstream" / data.name):
                    observed = run([a.tabix, path, region], env).stdout.splitlines()
                    check(observed == expected, f"Range query failed for {path.name} {region}")
                    report["region_queries"] += 1
                targets.append((region, digest(expected)))
        report["files"][name] = dict(records=n, sha256=sha(raw), bgzf_sha256=sha(data.read_bytes()),
                                     tbi_sha256=sha(index.read_bytes()), queries=targets)
        report["records"] += n
    check(report["records"] == 802119, "Unexpected R047 reconstructed row count")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "work", "bgzip", "tabix"):
        parser.add_argument("--" + name, type=Path, required=True)
    try:
        print(json.dumps(inspect(parser.parse_args()), sort_keys=True, separators=(",", ":")))
    except FileNotFoundError as error:
        print("SKIP3. Restore HTSlib and the 25 data and index pairs.", error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        print("FAIL2. Check BGZF, TBI, references and work directory.", error, file=sys.stderr)
        sys.exit(2)
