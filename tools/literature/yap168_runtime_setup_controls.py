#!/usr/bin/env python3
"""Actual setup refusal controls; no mocks, installations or network permission."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    root = args.out.absolute()
    root.mkdir(mode=0o700)
    resource = Path(__file__).resolve().parents[2] / "src/main/resources/org/jlinalg/omics/yap168-runtime"
    script = resource / "prepare_runtime.py"
    profile = json.loads((resource / "PROFILES.json").read_text())
    existing = root / "existing"
    existing.mkdir()
    sentinel = existing / "retain.bin"
    sentinel.write_bytes(b"Do not replace existing setup\x00\xff\n")
    original = sentinel.read_bytes()
    offline = root / "corrupt-offline"
    offline.mkdir()
    (offline / profile["cutadapt_wheels"][0]["filename"]).write_bytes(b"Invalid original wheel\n")
    cases = [("no-permission", root / "no-permission", [], 3),
             ("existing", existing, [], 2),
             ("corrupt-offline", root / "corrupt-result", ["--offline-directory", str(offline)], 2)]
    results = []
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for name, output, options, expected in cases:
        command = [sys.executable, "-B", str(script), "--out", str(output)] + options
        result = subprocess.run(command, env=env, capture_output=True, timeout=90)
        (root / (name + ".stdout")).write_bytes(result.stdout)
        (root / (name + ".stderr")).write_bytes(result.stderr)
        assert result.returncode == expected, (name, result.returncode, result.stderr)
        assert not (output / "COMPLETED.json").exists()
        if name != "existing":
            failure = json.loads((output / "FAILURE.json").read_text())
            assert failure["status"] == ("SKIP3" if expected == 3 else "FAIL2")
            assert "Skip dependent analysis" in failure["required_action"]
            assert (output / "WARNINGS.md").is_file()
        results.append({"case": name, "exit_code": result.returncode, "completed_setup": False})
    assert sentinel.read_bytes() == original
    assert sorted(p.name for p in existing.iterdir()) == ["retain.bin"]
    (root / "SUMMARY.json").write_text(json.dumps({"status": "THREE_ACTUAL_SETUP_REFUSAL_CONTROLS_PASSED", "cases": results,
          "existing_sentinel_sha256": hashlib.sha256(original).hexdigest(), "analysis_performed": False}, indent=2) + "\n")
    print("Three real setup refusal controls passed; existing output preserved.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
