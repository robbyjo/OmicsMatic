"""Compare FragPipe LFQ headless run and plan diagnostics without installing a search engine."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def invoke(args, cwd, env, log, timeout):
    with log.open("xb") as capture:
        proc = subprocess.run(list(map(str, args)), stdout=capture, stderr=subprocess.STDOUT,
                              cwd=cwd, env=env, timeout=timeout)
    return proc.returncode, log.read_text(encoding="utf-8", errors="replace")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("install", "example", "fasta", "out"):
        p.add_argument("--" + option, type=Path, required=True)
    p.add_argument("--java-home", type=Path, required=True)
    p.add_argument("--jar", type=Path)
    args = p.parse_args()
    install, example, fasta, out = (f.resolve() for f in (args.install, args.example, args.fasta, args.out))
    out.mkdir(parents=True, exist_ok=False)
    home = out / "private-home"
    home.mkdir()
    windows = os.name == "nt"
    launcher = install / ("bin/fragpipe.bat" if windows else "bin/fragpipe")
    java = args.java_home / ("bin/java.exe" if windows else "bin/java")
    # Keep wrapper settings private and avoid unsolicited update checks during validation.
    opts = f'"-Duser.home={home}" -Dhttp.proxyHost=127.0.0.1 -Dhttp.proxyPort=9 -Dhttps.proxyHost=127.0.0.1 -Dhttps.proxyPort=9'
    env = dict(os.environ, JAVA_HOME=str(args.java_home), JAVA_OPTS=opts, APPDATA=str(home),
               LOCALAPPDATA=str(home), USERPROFILE=str(home), HOME=str(home))
    help_exit, help_text = invoke([launcher, "--help"], out, env, out / "help.log", 120)
    assert help_exit in (0, 1)
    version = next(v for v in ["18.0", "24.0"] if f"FragPipe v{v}" in help_text)
    for switch in ["--headless", "--manifest", "--workflow", "--workdir", "--dry-run"]:
        assert switch in help_text
    marker = "MSFragger is currently required" if version == "18.0" else "MSFragger path or version does not exist"
    original_workflow = install / "workflows/LFQ-MBR.workflow"
    workflow = out / "LFQ.workflow"
    workflow.write_text(original_workflow.read_text(encoding="utf-8") + "\ndatabase.db-path=" + fasta.as_posix() + "\n", encoding="utf-8")
    manifest = out / "technical.fp-manifest"
    manifest.write_text(example.as_posix() + "\ttechnical\t1\tDDA\n", encoding="utf-8")
    cases = []
    for dry in (True, False):
        mode = "dry-run-original" if dry else "run-original"
        work = out / ("work-" + mode)
        work.mkdir()
        flags = ["--workflow", workflow, "--manifest", manifest, "--threads", "1", "--ram", "2"]
        exitcode, message = invoke([launcher, "--headless", *flags, "--workdir", work] + (["--dry-run"] if dry else []),
                                  out, env, out / (mode + ".log"), 180)
        assert exitcode == 1 and marker in message, (version, mode, exitcode, message[-800:])
        assert "It's a dry-run, not running the commands." not in message
        assert not any(work.rglob("*protein.tsv"))
        record = dict(mode=mode, original_exit=exitcode, dependency_diagnostic=marker, original_protein_reports=0,
                      direct_log_sha256=digest(out / (mode + ".log")))
        if args.jar:
            dest = out / ("packaged-" + mode)
            code, status = invoke([java, "-jar", args.jar.resolve(), "fragpipe", mode, "--executable", launcher,
                                   *flags, "--out", dest, "--no-config", "--no-log"], out, env, out / ("adapter-" + mode + ".log"), 240)
            assert code == 3 and "MSFragger" in status and (dest / "WARNINGS.md").is_file(), (code, status[-1200:])
            assert not any(dest.rglob("*protein.tsv")) and marker in (dest / "original.log").read_text(errors="replace")
            record.update(adapter_exit=code, adapter_status=json.loads((dest / "analysis-status.json").read_text())["status"],
                          adapter_warning_sha256=digest(dest / "WARNINGS.md"))
        cases.append(record)
    data = dict(version=version, platform=os.name, launcher_sha256=digest(launcher), help_exit=help_exit,
                help_sha256=digest(out / "help.log"), workflow_template_sha256=digest(original_workflow),
                example_sha256=digest(example), fasta_sha256=digest(fasta), cases=cases,
                jar_sha256=digest(args.jar) if args.jar else None)
    (out / "headless.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
