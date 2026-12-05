"""Run negative tests of the packaged CELLECT chromosome-block reader on real completed input."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","reference","sumstats","blocks","work","out"):
        parser.add_argument("--"+key, required=True, type=Path)
    args = parser.parse_args()
    source = (args.blocks / "chr1/results").resolve(strict=True)
    real = json.loads((source/"run.json").read_bytes())
    if real["chromosome"] != 1 or real["status"] != "completed":
        raise ValueError("A complete original chromosome 1 score block is required.")
    cases = {}
    with tempfile.TemporaryDirectory(dir=args.work, prefix="recovery-") as tmp:
        root = Path(tmp)
        for case, code, diagnostic in [
                ("missing_reference_block", 3, "Restore required CELLECT input"),
                ("changed_reference_identity", 2, "reference inputs differ"),
                ("changed_score_bytes", 2, "Changed reusable LD score file")]:
            blocks = root/case/"blocks"
            blocks.mkdir(parents=True)
            if case != "missing_reference_block":
                meta = json.loads(json.dumps(real))
                target = blocks/"chr1/results"
                target.mkdir(parents=True)
                if case == "changed_reference_identity":
                    meta["reference_sha256"]["bim"] = "0" * 64
                else:
                    (target/"scores").mkdir()
                    for name in meta["outputs_sha256"]:
                        path = target/name
                        if name.endswith("all_genes_in_dataset.1.l2.M"):
                            path.write_text("0\n")
                        else:
                            path.symlink_to(source/name)
                (target/"run.json").write_text(json.dumps(meta))
            output = root/case/"run"
            cmd = ["java","-Xmx512m","-jar",str(args.jar),"cellect","prioritize","--reference",str(args.reference),
                   "--sumstats",str(args.sumstats),"--ld-scores",str(blocks),"--out",str(output)]
            result = subprocess.run(cmd, capture_output=True, text=True)
            warning = (output/"WARNINGS.md").read_text()
            ok = result.returncode == code and diagnostic in warning and diagnostic in result.stderr and not (output/"results").exists()
            if not ok:
                raise ValueError("Unexpected recovery for " + case + ". See " + warning[:600])
            cases[case] = {"exit":result.returncode,"prompt_for_restoration_or_recomputation":True,
                           "warning_in_cli_and_file":True,"scientific_results_absent":True}
    digest = hashlib.sha256()
    with args.jar.open("rb") as fh:
        for data in iter(lambda:fh.read(2**20),b""):
            digest.update(data)
    with args.out.open("x") as out:
        out.write(json.dumps(dict(jar_sha256=digest.hexdigest(),cases=cases),indent=2)+"\n")


if __name__ == "__main__":
    main()
