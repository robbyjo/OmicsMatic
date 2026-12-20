# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise both counting units on the public paired GATK 4.7 FilterMutectCalls control."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import tempfile


def variants(vcf):
    return [s.split("\t") for s in vcf.decode("utf8").splitlines() if not s.startswith("#")]


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "unfiltered", "filtered", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Use a fresh result file.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply the Java executable with --java.")
    helper = Path(__file__).with_name("verify_exome_tmb.py")
    spec = importlib.util.spec_from_file_location("control", helper)
    control = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(control)
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True),
                 unfiltered=args.unfiltered, filtered=args.filtered, verifier=Path(__file__), helper=helper)
    before = {key + "_sha256": control.sha(p) for key, p in paths.items()}
    assert before["unfiltered_sha256"] == "2eadab608e98376b3e4338796c1f3b296761f7c117edccb7a45ff593c39066f1"
    raw, output = args.unfiltered.read_bytes(), args.filtered.read_bytes()
    assert any(b"FilterMutectCalls" in line and b"4.7.0.0" in line for line in output.splitlines()
               if line.startswith(b"##GATKCommandLine=")), "Supply GATK 4.7.0.0 FilterMutectCalls output."
    inputs, results = variants(raw), variants(output)
    assert len(inputs) == len(results) == 2337
    assert all(a[:5] == b[:5] and a[6] == "." and b[6] != "." for a, b in zip(inputs, results))
    assert [r for r in raw.splitlines() if r.startswith(b"#CHROM")] == [
        r for r in output.splitlines() if r.startswith(b"#CHROM")]
    pk = hashlib.sha256(("\n".join("\t".join(r) for r in results) + "\n").encode()).hexdigest()
    cmd = [paths["java"], "-jar", paths["jar"], "exome-tmb"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="tmb-paired-") as tmp:
        root = Path(tmp)
        cases["unfiltered"] = control.verify(root, cmd, "unfiltered", raw, bases=1000000, status="failed")
        for unit in ("record", "allele"):
            cases[unit] = control.verify(root, cmd, unit, output, unit=unit, bases=1000000)
            assert cases[unit]["summary"]["records"] == len(results)
    assert before == {key + "_sha256": control.sha(p) for key, p in paths.items()}
    report = dict(status="verified", cases=cases, body_sha256=pk, **before,
                  scope="GATK paired filtering control. The synthetic one-Mb denominator checks arithmetic only.")
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
