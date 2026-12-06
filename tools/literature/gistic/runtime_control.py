"""Run an interface-only Linux process control for the registered GISTIC adapter."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

WORKER = '''#!/usr/bin/env python3
import sys
from pathlib import Path
args=dict(zip(sys.argv[1::2],sys.argv[2::2],strict=True))
if args['-rx']!='1' or args['-savegene']!='1' or args['-savedata']!='0' or args['-saveseg']!='0':
    raise ValueError("study switches were not forwarded")
mode=Path(args['-refgene']).read_text().strip()
print("process control "+mode)
if mode=='failure':
    print("intentional process failure",file=sys.stderr)
    sys.exit(7)
if mode=='missing-runtime':
    print("error while loading shared libraries: libmwcontrol.so",file=sys.stderr)
    sys.exit(127)
out=Path(args['-b'])
if not Path(args['-seg']).is_file(): raise ValueError('SEG path inaccessible')
out.joinpath('scores.gistic').write_text('Type\\tChromosome\\tStart\\tEnd\\t-log10(q-value)\\tG-score\\taverage amplitude\\tfrequency\\nAmp\\t1\\t1\\t2\\t0\\t0\\t0\\t0\\n')
out.joinpath('all_lesions.conf_99.txt').write_text('Unique Name\\tDescriptor\\tWide Peak Limits\\tPeak Limits\\tRegion Limits\\tq values\\tResidual q values after removing segments shared with higher peaks\\tBroad or Focal\\tAmplitude Threshold\\tS1\\n')
'''


def check(jar, scratch, java):
    with jar.open("rb") as stream:
        jar_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    results = {}
    with tempfile.TemporaryDirectory(dir=scratch, prefix="interface-") as tmp:
        base = Path(tmp)
        control = base / "interface fixture"
        control.write_text(WORKER)
        control.chmod(0o700)
        seg = base / "sample segment.tsv"
        seg.write_text("S1\t1\t1\t2\t1\t0\n")
        for mode, expected in [("success", 0), ("failure", 2), ("missing-runtime", 3)]:
            refgene = base / "reference"
            refgene.write_text(mode)
            out = base / mode
            args = [java, "-jar", str(jar), "gistic", "run", "--segments", str(seg), "--refgene", str(refgene),
                    "--executable", str(control), "--remove-x", "true", "--save-gene", "true",
                    "--save-data", "false", "--save-seg", "false", "--out", str(out)]
            process = subprocess.run(args, capture_output=True, text=True, timeout=120)
            status = json.loads((out / "analysis-status.json").read_text())
            assert process.returncode == status["exit_code"] == expected, (process.stderr, mode)
            assert (out / "gistic.stdout.log").read_text().strip() == "process control " + mode
            if expected:
                assert not (out / "raw").exists() and not (out / "scores.tsv").exists()
                assert (out / "gistic.stderr.log").stat().st_size and (out / "WARNINGS.md").is_file()
            else:
                assert (out / "raw/scores.gistic").is_file() and (out / "lesions.tsv").is_file()
                with (out / "scores.tsv").open() as f:
                    row, = csv.DictReader(f, delimiter="\t")
                assert row["direction"] == "AMP" and row["end"] == "2"
            results[mode] = status
    return dict(status="PASS", scope="Synthetic Linux process and argument transport; original significance engine remains untested.",
                jar_sha256=jar_hash, cases=results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("jar", type=Path)
    cli.add_argument("scratch", type=Path)
    cli.add_argument("--java", default="java")
    args = cli.parse_args()
    print(json.dumps(check(args.jar.resolve(), args.scratch, args.java), indent=2))
