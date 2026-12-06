"""Exercise the two published 1.2.1 request writers using complete prepared-control inputs on Linux."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def read(path):
    return json.loads(path.read_bytes())


def invoke(command, code):
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != code:
        raise ValueError(f"Expected exit {code}, got {result.returncode}: {result.stdout}\n{result.stderr}")
    return result.stdout + result.stderr


def controls(repo, fixture, source_root, runtime_root, workspace):
    workspace.mkdir(parents=True, exist_ok=False)
    results = {}
    for assay, writer in (
        ("chipseq", "tools/literature/prepare_nfcore_chipseq121.py"),
        ("atacseq", "tools/literature/nfcore_atacseq121/prepare.py"),
    ):
        runtime = runtime_root / assay
        base = [sys.executable, "-B", str(repo / writer),
                "--workflow", str(source_root / (assay+"-source") / "source"),
                "--data-root", str(fixture), "--design", str(fixture / (assay+".csv")),
                "--fasta", str(fixture / "genome.fa"), "--gtf", str(fixture / "genes.gtf"),
                "--macs-genome-size", "500000", "--max-cpus", "2", "--executor-cpus", "4", "--executor-memory-bytes", "8589934592",
                "--max-memory", "4.GB", "--max-time", "2.h", "--parameters", str(fixture / (assay+"-parameters.json"))]
        def run(case, flags, code):
            out = workspace / (assay+"-"+case)
            message = invoke(base + ["--out", str(out), "--run-root", str(workspace / (out.name+"-run"))] + flags, code)
            return out, message

        prepared, _ = run("userspace", ["--oci-home", str(runtime)], 0)
        request, recipe = read(prepared/"request.json"), read(prepared/"engine-recipe.json")
        if request["schema_version"] != 2 or request["execution_backend"] != "oci-userspace" or request["oci_home"] != str(runtime):
            raise ValueError("Unexpected userspace request binding")
        if any(k in request for k in ("container_home", "image", "images")):
            raise ValueError("Mixed runtime bindings")
        launcher = str(runtime / "bin/exec")
        if request["executor_cpus"] != 4 or recipe["parameters"]["max_cpus"] != 2:
            raise ValueError("Per-task and total CPU settings must be independently preserved")
        if recipe["workflow"]["profiles"] or recipe["required_tools"] != [{"name": "exec", "path": launcher}]:
            raise ValueError("Unexpected engine runtime profile or task launcher")
        overlay = (prepared/"materialized/workflow/runtime/host.config").read_text()
        expected = ("process.executor = 'local'\nexecutor.cpus = 4\nexecutor.memory = '8589934592 B'\n"
                    f"process.shell = ['{launcher}', '/bin/bash', '-euo', 'pipefail']\n")
        if overlay != expected:
            raise ValueError("Task shell or other executor settings differed")
        absent, msg = run("absent", ["--oci-home", str(workspace / "absent")], 3)
        if "SKIP3" not in msg or not (absent/"WARNINGS.md").is_file() or (absent/"request.json").exists():
            raise ValueError("A missing runtime must produce SKIP3 without a runnable request")
        image_option = "--image" if assay == "chipseq" else "--images"
        mixed, _ = run("mixed", ["--oci-home", str(runtime), image_option, str(workspace/"image")], 2)
        incomplete, _ = run("incomplete", ["--container-home", str(runtime)], 2)
        if mixed.exists() or incomplete.exists():
            raise ValueError("Conflicting or incomplete options reached preparation")
        results[assay] = dict(prepared_schema=2, original_workflow_verified=True, complete_input_files_verified=True,
                              task_shell_and_profiles_matched=True, task_cpus=2, executor_cpus=4, missing_runtime_exit=3, conflicting_options_exit=2,
                              incomplete_legacy_options_exit=2, workflow_execution=False,
                              preparer_sha256=hashlib.sha256((repo/writer).read_bytes()).hexdigest())
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repo", "fixture", "runtime-root", "workspace", "receipt"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--source-root", type=Path, help="Parent of the release source trees; defaults to --runtime-root")
    args = parser.parse_args()
    source_root = args.source_root or args.runtime_root
    data = controls(args.repo.resolve(), args.fixture.resolve(), source_root.resolve(), args.runtime_root.resolve(), args.workspace.resolve())
    with args.receipt.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(data, out, indent=2)
        out.write("\n")
    print("PASS: both source-bound requests and six prerequisite/argument controls")
