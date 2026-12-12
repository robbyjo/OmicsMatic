"""Regression checks for the P167 study runner's aggregate exit status and retry behavior."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import spyrrow_study_run as runner


class StudyStatusTest(unittest.TestCase):
    def test_missing_inputs_reach_process_exit(self):
        with TemporaryDirectory() as location:
            root = Path(location)
            result = subprocess.run([sys.executable, "-B", runner.__file__, "--inputs", str(root / "absent"),
                                     "--jar", str(root / "cli.jar"), "--interactions", str(root / "db.tsv"),
                                     "--out", str(root / "output")], capture_output=True, text=True)
            self.assertEqual(3, result.returncode)
            report = json.loads((root / "output" / "analysis-status.json").read_text())
            self.assertEqual("skipped", report["status"])
            self.assertIn("SKIP3", (root / "output" / "WARNINGS.md").read_text())

    def test_mixed_cases_preserve_completed_scores_and_label_failures(self):
        with TemporaryDirectory() as location:
            root = Path(location)
            (root / "cases.tsv").write_text("case\ngood\ninvalid\nunavailable\n")
            database = root / "interactions.tsv"
            jar = root / "cli.jar"
            args = ["run", "--inputs", str(root), "--jar", str(jar), "--interactions", str(database),
                    "--java", sys.executable, "--out", str(root / "output")]

            def child(command, **kwargs):
                dest = Path(command[command.index("--out") + 1])
                dest.mkdir()
                code = {"good": 0, "invalid": 2, "unavailable": 3}[dest.name]
                if code == 0:
                    (dest / "scores.tsv.gz").touch()
                return subprocess.CompletedProcess(command, code)

            hashes = {database: "7f2f420b199ec184aa5c2bc9a17be5c55fa90eeb2f5f0afed823cb7bb89a90f0", jar: "jar"}
            with patch.object(sys, "argv", args), patch.object(runner, "digest", side_effect=hashes.__getitem__), \
                    patch.object(runner.subprocess, "run", side_effect=child):
                self.assertEqual(2, runner.main())
            report = json.loads((root / "output" / "analysis-status.json").read_text())
            self.assertEqual(["good"], report["completed"])
            self.assertEqual(["invalid"], report["failed"])
            self.assertEqual(["unavailable"], report["skipped"])
            self.assertTrue((root / "output" / "good" / "scores.tsv.gz").is_file())
            self.assertIn("--case CASE", (root / "output" / "WARNINGS.md").read_text())


if __name__ == "__main__":
    unittest.main()
