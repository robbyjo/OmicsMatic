"""Run the packaged original or native CC-GWAS analysis on a prepared public BIP/SCZ pair."""
import argparse
import json
from pathlib import Path
import subprocess

from ccgwas_p035_release_inputs import digest


def run(args):
    if digest(args.jar, "sha256") != args.jar_sha256:
        raise ValueError("The requested package has a different checksum")
    args.out.mkdir(parents=True, exist_ok=False)
    prefix = args.out / "result"
    command = ["java", "-XX:ActiveProcessorCount=3", "-Xmx12g", "-jar", str(args.jar), "ccgwas", args.operation,
               "--a", str(args.a), "--b", str(args.b), "--parameters", str(args.parameters), "--out", str(prefix),
               "--no-log", "--no-config"]
    if args.operation == "analyze-original":
        if not args.r_library:
            raise ValueError("Supply the private CCGWAS R library")
        command.extend(["--r-library", str(args.r_library), "--save-all", "false"])
    with (args.out / "command.log").open("xb") as log:
        code = subprocess.run(command, stdout=log, stderr=log).returncode
    status_path = prefix / "analysis-status.json"
    status = json.loads(status_path.read_bytes()) if status_path.is_file() else None
    result = {"operation": args.operation, "jar_sha256": args.jar_sha256, "exit_code": code,
              "source_a_sha256": digest(args.a,"sha256"), "source_b_sha256": digest(args.b,"sha256"),
              "parameters_sha256": digest(args.parameters,"sha256"), "command": command, "status": status}
    (args.out / "receipt.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    if code:
        raise SystemExit(code)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=("analyze", "analyze-original"))
    for key in ("jar", "a", "b", "parameters", "out"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--r-library", type=Path)
    run(p.parse_args())
