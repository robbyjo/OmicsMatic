"""Check packaged reference-name guards and POSIX prerequisite recovery against the original controls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(root, jar, bindir, out):
    out.mkdir()
    env = {**os.environ, "PATH": str(bindir) + ":" + os.environ["PATH"]}
    checks = []
    def cli(label, operation, code, args):
        target = out / label
        proc = subprocess.run(["java", "-jar", jar, "bwa-meth", operation, *args, "--out", target],
                              env=env, text=True, capture_output=True, timeout=120)
        assert proc.returncode == code, (label, proc.returncode, proc.stderr)
        status = json.loads((target / "analysis-status.json").read_bytes())
        assert status["exit_code"] == code
        warning = (target / "WARNINGS.md").read_text() if code else ""
        if code:
            assert ("SKIP3" if code == 3 else "FAIL2") in warning
            assert not any((target / f).exists() for f in ("alignment.sam", "alignment.bam", "reference.fa", "reference.fa.bwameth.c2t"))
        checks.append(dict(label=label, operation=operation, exit_code=code, status=status["status"]))
        return target, warning

    for label in ["r_prefix", "f_prefix", "region_colon", "alias"]:
        case = root / label
        fa = case / "ref.fa"
        native, _ = cli(label+"-native", "prepare-reference", 0, ["--reference", fa])
        assert sha(native / "reference.fa.bwameth.c2t") == sha(case / "ref.fa.bwameth.c2t")
        checks[-1]["matches_source_conversion"] = True
        original = ["--bwameth", bindir / "bwameth.py"]
        ext = out / ("source-index-"+label)
        ext.mkdir()
        for f in sorted(case.glob("ref.fa*")):
            (ext / f.name.replace("ref.fa", "reference.fa", 1)).symlink_to(f)
        for op, src in [("index", ["--reference", fa]), ("align", ["--index", ext, "--read1", case / "reads.fastq.gz"])]:
            _, warning = cli(label+"-"+op, op, 2, original + src)
            assert "Rename these contigs consistently" in warning
    fa = root / "baseline/ref.fa"
    script = out / "installed-bwameth"
    script.write_text("#!/nonexistent/omicsmatic-bwameth-interpreter\n")
    script.chmod(0o700)
    _, missing = cli("missing-interpreter", "index", 3, ["--reference", fa, "--bwameth", script])
    assert "interpreter" in missing.lower()
    script.write_text("#!/bin/sh\nexit 2\n")
    cli("runtime-failure", "index", 2, ["--reference", fa, "--bwameth", script])
    report = dict(status="PASS", jar_sha256=sha(jar), qualification="Actual packaged CLI on Linux", checks=checks)
    (out / "ORIGINAL-CONTIG-GUARDS.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("original_controls", "jar", "runtime_bin", "new_output"):
        p.add_argument(name, type=Path)
    a=p.parse_args()
    check(a.original_controls.resolve(), a.jar.resolve(), a.runtime_bin.resolve(), a.new_output.resolve())
