"""Verify native MTAG calculations against versioned upstream outputs and paper claims."""
import argparse
import json
from pathlib import Path
import shutil
import tempfile
import controls
import studies


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--archive", type=Path, default=Path(__file__).resolve().parents[3]
                        / "docs/literature/mtag-workflow-development/controls.zip")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--examples", type=Path, help="New directory for the original controls' inputs")
    parser.add_argument("--offline", action="store_true", help="Only compare the archived runs")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        report = controls.compare(args.jar, args.java, root, args.archive)
        if args.offline:
            report["skipped"]["paper_audit"] = "Offline mode. Run without --offline to check the papers."
        else:
            report["papers"] = studies.audit()
        if args.examples:
            shutil.copytree(root, args.examples, ignore=shutil.ignore_patterns("result", "*.log", "*.config.yaml"))
        with args.out.open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")


if __name__ == "__main__":
    main()
