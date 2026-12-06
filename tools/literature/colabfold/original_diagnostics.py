"""Exercise ColabFold missing prerequisites and biologically mismatched or malformed inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "runtime", "data", "msa", "work", "out"):
        p.add_argument("--" + key, required=True, type=Path)
    p.add_argument("--test-counts", action="store_true")
    a = p.parse_args()
    a.work.mkdir(exist_ok=False)
    broken = a.work / "bad.a3m"
    broken.write_text("#1,1\t1,1\n" + a.msa.read_text())
    opts = {"--msa":str(a.msa), "--runtime-dir":str(a.runtime), "--data":str(a.data),
            "--target":"JAG1","--num-models":"1","--num-recycle":"0"}
    tests = {
        "missing-runtime":({"--runtime-dir":str(a.work / "absent")}, 3),
        "missing-python":({"--runtime-dir":str(a.work)}, 3),
        "missing-weights":({"--data":str(a.work)}, 3),
        "missing-msa":({"--msa":str(a.work/"absent.a3m")}, 3),
        "wrong-uniprot-target":({"--target":"NOTCH2"}, 2),
        "wrong-chain-lengths":({"--msa":str(broken),"--target":"JAG1-NOTCH2"}, 2)
    }
    if a.test_counts:
        tests.update({"zero-models":({"--num-models":"0"},2), "zero-seeds":({"--num-seeds":"0"},2)})
    cases = {}
    for name, (overrides, code) in tests.items():
        output = a.work / name
        command = ["java","-jar",str(a.jar),"colabfold","predict-original"]
        for k,v in (opts | overrides).items():
            command.extend([k,v])
        res = subprocess.run(command + ["--out",str(output)], capture_output=True,text=True)
        files = sorted(f.name for f in output.iterdir()) if output.is_dir() else []
        statuses = [json.loads(f.read_text()) for f in output.glob("analysis-status.json")]
        if res.returncode != code or any(f.endswith(".pdb") or "_scores_rank_" in f for f in files):
            raise ValueError(f"{name} returned {res.returncode} instead of {code}: {res.stderr[-500:]}")
        cases[name]={"expected_exit":code,"observed_exit":res.returncode,"published_scientific_files":0,
                     "analysis_status":statuses[0].get("status") if statuses else None}
    with a.jar.open("rb") as fh:
        sha = hashlib.file_digest(fh, "sha256").hexdigest()
    a.out.write_text(json.dumps({"status":"PASS","jar_sha256":sha,"cases":cases},indent=2)+"\n")


if __name__ == "__main__":
    main()
