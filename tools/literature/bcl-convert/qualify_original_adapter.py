#!/usr/bin/env python3
"""Exercise the packaged BCL Convert adapter's process protocol without the licensed vendor software."""
import argparse
import hashlib
import json
import os
import re
import shutil
from pathlib import Path
import subprocess


STAND_IN = '''#!/usr/bin/env python3
import gzip, os, sys
from pathlib import Path

mode = os.environ["BCL_ADAPTER_TEST_CASE"]
if sys.argv[1:] == ["--version"]:
    print(("Software Version 3.9.3" if mode == "help-identification" else "BCL Convert Software Version 3.9.3") + " (protocol test double)")
    sys.exit(0)
expected = ["--bcl-input-directory", "--sample-sheet", "--strict-mode", "--output-directory"]
if sys.argv[1:] == ["--help"]:
    print("protocol test double: " + " ".join(expected))
    sys.exit(0)
assert sys.argv[1::2] == expected
run, sheet, strict, directory = sys.argv[2::2]
assert (Path(run) / "RunInfo.xml").is_file() and Path(sheet).is_file() and strict == "true"
assert directory == "fastqs" and not Path(directory).exists()
if mode == "nonzero":
    sys.exit(17)
folder = Path(directory)
reports = folder / "Reports"
reports.mkdir(parents=True)
first = "Control_S1_L001_R1_001.fastq.gz"
if mode != "incomplete":
    with gzip.open(folder / first, "wt") as stream:
        stream.write("@test 1:N:0:AAAA\\nACGT\\n+\\nIIII\\n")
(reports / "Demultiplex_Stats.csv").write_text("Lane,SampleID,# Reads\\n1,Control,1\\n")
(reports / "fastq_list.csv").write_text("RGID,RGSM,RGLB,Lane,Read1File,Read2File\\na,Control,Unknown,1," + first + ",\\n")
if mode == "warning":
    logs = folder / "Logs"
    logs.mkdir()
    (logs / "Warnings.log").write_text("protocol test double warning\\n")
'''


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    stage = args.out.resolve()
    stage.mkdir()
    run = stage / "Run"
    (run / "Data/Intensities/BaseCalls").mkdir(parents=True)
    (run / "RunInfo.xml").write_text("<RunInfo/>")
    sheet = run / "SampleSheet.csv"
    sheet.write_text("[Data]\nSample_ID,index\nControl,AAAA\n")
    fake = stage / "protocol-test-double"
    fake.write_text(STAND_IN)
    fake.chmod(0o700)
    rows = {}
    for name, code, status in [
        ("missing", 3, "skipped"), ("wrong-version", 3, "skipped"),
        ("nonzero", 2, "failed"), ("incomplete", 2, "failed"),
        ("complete", 0, "completed"), ("help-identification", 0, "completed"),
        ("warning", 0, "completed-with-warnings"),
    ]:
        out = stage / name
        command = ["java", "-jar", str(jar), "bcl-convert", "convert-original",
                   "--run-folder", str(run), "--sample-sheet", str(sheet), "--out", str(out),
                   "--require-version", "3.6.3" if name == "wrong-version" else "3.9.3",
                   "--no-config", "--no-log"]
        env = dict(os.environ, BCL_ADAPTER_TEST_CASE=name)
        env.pop("BCL_CONVERT_EXECUTABLE", None)
        if name != "missing":
            command += ["--executable", str(fake)]
        child = subprocess.run(command, text=True, capture_output=True, env=env, timeout=90)
        recorded = json.loads((out / "analysis-status.json").read_text())
        assert child.returncode == code and recorded == {"status": status, "exit_code": code}, (name, child, recorded)
        assert (out / "fastqs").exists() == (code == 0)
        if code or name == "warning":
            warning = (out / "WARNINGS.md").read_text()
            assert ("SKIP3" if code == 3 else "FAIL2" if code == 2 else "Warnings.log") in warning
        if code == 0:
            assert (out / "fastqs/fastq-list-relative.csv").is_file()
            manifest = (out / "manifest.yaml").read_text()
            for key in ("pf_templates", "template_fastq_files"):
                assert re.search(r"^" + key + r": 1$", manifest, re.MULTILINE)
        rows[name] = {"exit": code, "status": status, "fastq_output_present": code == 0}
    result = {
        "scope": "Packaging, process arguments, input/output validation and warnings. The local stand-in only checks the process protocol.",
        "vendor_software_downloaded": False, "vendor_software_invoked": False,
        "genuine_basecall_conversion": "skipped", "jar_sha256": digest(jar),
        "runtime_availability": {
            "BCL_CONVERT_EXECUTABLE_set": bool(os.getenv("BCL_CONVERT_EXECUTABLE")),
            "bcl_convert_on_path": bool(shutil.which("bcl-convert")),
            "standard_paths_present": {p: Path(p).is_file() for p in (
                "/usr/local/bin/bcl-convert", "/usr/bin/bcl-convert",
                "/opt/illumina/bin/bcl-convert", "/opt/bcl-convert/bin/bcl-convert")},
        },
        "verifier_sha256": digest(Path(__file__)), "cases": rows,
    }
    (stage / "qualified.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
