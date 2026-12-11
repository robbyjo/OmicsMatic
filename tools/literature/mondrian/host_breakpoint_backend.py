"""Configure Cromwell to run the original relocated Mondrian breakpoint image tools natively on Linux."""
import argparse
import os
from pathlib import Path
import shlex
from tempfile import TemporaryDirectory


def executable(path, body):
    path.write_text("#!/bin/sh\nset -eu\n" + body, encoding="utf-8")
    path.chmod(0o700)


def configure(root, destination):
    conda = root.resolve(strict=True) / "opt/conda"
    native = conda / "bin"
    blossom = root / "src/blossomv"
    python_scripts = ("destruct", "pypeliner_delegate", "breakpoint_utils")
    for tool in (*python_scripts, "python", "perl", "vcf-sort", "bgzip", "tabix", "bowtie", "destruct_aligntrue"):
        if not os.access(native / tool, os.X_OK):
            raise FileNotFoundError("Restore the original breakpoint image tool " + tool)
    if not blossom.is_dir():
        raise FileNotFoundError("Restore the original image's editable blossomv dependency")
    if destination.exists():
        raise FileExistsError("Choose a new configuration directory")
    # Cromwell embeds the launch command in a multiline HOCON string.
    if any(c in str(destination) for c in ("\n", "\r", '"""')):
        raise ValueError("Choose a single-line directory name without triple quotation marks")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as temporary:
        prepared = Path(temporary) / "backend"
        scripts = prepared / "bin"
        scripts.mkdir(parents=True)
        for name in (*python_scripts, "vcf-sort"):
            interpreter = "perl" if name == "vcf-sort" else "python"
            executable(scripts / name, "exec " + shlex.join([str(native / interpreter), str(native / name)]) + ' "$@"\n')
        tool_path = str(destination / "bin") + ":" + str(native) + ":/usr/bin:/bin"
        variables = {"PATH":tool_path, "PYTHONPATH":str(blossom),
                     "LANG":"C.UTF-8", "LC_ALL":"C.UTF-8", "OPENBLAS_NUM_THREADS":"1",
                     "MKL_NUM_THREADS":"1", "OMP_NUM_THREADS":"1"}
        exports = "\n".join("export " + k + "=" + shlex.quote(v) for k,v in variables.items())
        executable(prepared / "run-task", exports + '\nexec /bin/bash "$@"\n')
        # Omitting the docker runtime attribute makes Cromwell localize to ordinary host paths.
        config = """include required(classpath("application"))
call-caching.enabled = false
docker.hash-lookup.enabled = false
system.max-concurrent-workflows = 1
backend {
  default = "OriginalImageTools"
  providers.OriginalImageTools {
    actor-factory = "cromwell.backend.impl.sfs.config.ConfigBackendLifecycleActorFactory"
    config {
      concurrent-job-limit = 2
      filesystems.local.localization = ["hard-link", "copy"]
      run-in-background = true
      runtime-attributes = """ + '"""Int? cpu\nString? walltime"""' + """
      submit = """ + '"""' + shlex.quote(str(destination / "run-task")) + ' "${script}"' + '"""' + """
    }
  }
}
"""
        (prepared / "host.conf").write_text(config, encoding="utf-8")
        prepared.rename(destination)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rootfs", required=True, type=Path, help="Unpacked, verified breakpoint OCI image filesystem")
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    try:
        configure(args.rootfs.resolve(), args.out.resolve())
    except (OSError, ValueError) as exc:
        cli.exit(2, "ERROR: " + str(exc) + "\n")
    print(args.out / "host.conf")


if __name__ == "__main__":
    main()
