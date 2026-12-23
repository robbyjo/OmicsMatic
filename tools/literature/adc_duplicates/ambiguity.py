# SPDX-License-Identifier: GPL-3.0-or-later
"""Show why incomplete and many-to-many joins cannot be treated as ordinary 01a results."""
import argparse
import json
from pathlib import Path

from reference import SCRIPTS, digest, original, run, sha
from verify import EX


def main(args):
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    root = args.out
    root.mkdir(parents=True)
    scripts, info = original(args, root)
    results = {}
    for name in ("complete", "overlap", "incomplete", "missing-key"):
        d = root / name
        (d / "tmp").mkdir(parents=True)
        (d / SCRIPTS[0]).write_bytes(scripts[SCRIPTS[0]])
        for source, target in (("pairs.tsv", "tmp/adc_dup.con"), ("missing.tsv", "tmp/adc_dup.imiss"),
                               ("uds.tsv", "uds.tsv"), ("mds.tsv", "mds.tsv")):
            data = (EX / source).read_bytes()
            if name == "overlap" and source == "uds.tsv":
                data += data.splitlines()[2] + b"\n"
            if name == "incomplete" and source == "uds.tsv":
                data = data.replace(b"NACC3", b"NACC33")
            if name == "missing-key":
                data = data.replace(b"NACC3", b"999")
            (d / target).write_bytes(data)
        trace = run(d, args.rscript, "--vanilla", SCRIPTS[0])
        raw = (d / "tmp/adc_dup_remove.tmp").read_bytes().replace(b"\r\n", b"\n")
        actual = [line.split()[1] for line in raw.decode().splitlines()]
        expected = {"complete": [7, 8, 10, 9, 2, 3, 6], "overlap": [1, 1, 2, 8, 9, 3, 6],
                    "incomplete": [4, 7, 8, 10, 9, 2, 6], "missing-key": [4, 7, 8, 10, 9, 2, 6]}
        assert actual == [f"01_NACC{i}" for i in expected[name]]
        fallback = "defaulting to 'length'" in trace
        assert fallback == (name == "overlap")
        code = 0 if name == "complete" else 2
        log = run(d, args.java, "-jar", args.jar, "study-stats", "adc-duplicates", "--source", "con",
                  "--input", "tmp/adc_dup.con", "--missing", "tmp/adc_dup.imiss",
                  "--uds", "uds.tsv", "--mds", "mds.tsv", "--out", "review", "--no-config", "--no-log",
                  code=code)
        if code:
            assert "FAIL2" in log and not (d / "review/script-01a.txt").exists()
            assert not (d / "review/review.tsv").exists()
        else:
            assert raw == (d / "review/script-01a.txt").read_bytes()
        results[name] = dict(original_rows=len(actual), distinct_ids=len(set(actual)),
                             aggregated_counts=fallback, original_sha256_lf=digest(raw), native_exit=code)
    info.update(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)), results=results)
    (root / "checked.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf8")
    print("Matched the complete join. Confirmed three diagnostic refusals.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "jar", "java", "rscript", "out"):
        parser.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=True)
    main(parser.parse_args())
