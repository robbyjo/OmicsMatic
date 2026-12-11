"""Configure a local Cromwell backend for a caller-supplied PRoot and two installed OCI images."""
import argparse
import json
import os
from pathlib import Path
import re
import shlex
import sys


def configure(args):
    config = Path(args.out).resolve()
    image_map = Path(args.images).resolve(strict=True)
    registry = json.loads(image_map.read_bytes())
    if not registry:
        raise ValueError("Supply at least one pinned image")
    for name, image in registry.items():
        if not re.fullmatch(r"[a-z0-9./:_-]+@sha256:[0-9a-f]{64}", name):
            raise ValueError("An image reference must include its repository and SHA-256 digest")
        if not Path(image["rootfs"]).is_dir() or not Path(image["config"]).is_file():
            raise ValueError("Restore the image rootfs and original OCI config JSON")
    options = [sys.executable, str(Path(__file__).resolve()), "task", str(image_map),
               str(Path(args.proot).resolve(strict=True)), args.host_lib or "-"]
    template = """include required(classpath("application"))
call-caching.enabled = false
docker.hash-lookup.enabled = false
system.max-concurrent-workflows = 1
backend {
  default = "MondrianLocal"
  providers.MondrianLocal {
    actor-factory = "cromwell.backend.impl.sfs.config.ConfigBackendLifecycleActorFactory"
    config {
      concurrent-job-limit = 2
      filesystems.local.localization = ["hard-link", "copy"]
      run-in-background = true
      runtime-attributes = """ + '"""String docker\nString? singularity\nInt? cpu\nString? walltime"""' + """
      submit-docker = """ + '"""' + shlex.join(options) + ' "${docker}" "${cwd}" "${docker_cwd}" "${job_shell}" "${docker_script}"' + '"""' + """
    }
  }
}
"""
    with config.open("x", encoding="utf-8") as out:
        out.write(template)


def run_task(args):
    images = json.loads(Path(args.images).read_bytes())
    image = images[args.image]
    rootfs = Path(image["rootfs"]).resolve(strict=True)
    host_dir = Path(args.host_dir).resolve(strict=True)
    guest_dir = Path(args.guest_dir)
    if not guest_dir.is_absolute() or ".." in guest_dir.parts:
        raise ValueError("Cromwell supplied an invalid container execution directory")
    image_env = json.loads(Path(image["config"]).read_bytes())["config"].get("Env", [])
    tool_env = dict(line.split("=", 1) for line in image_env)
    tool_env.update({"HOME":"/tmp", "OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})
    command = [args.proot, "-0", "-r", str(rootfs), "-b", "/dev", "-b", "/proc",
               "-b", str(host_dir)+":"+str(guest_dir), "-w", str(guest_dir),
               "/usr/bin/env", "-i", *[key+"="+value for key,value in tool_env.items()],
               args.job_shell, args.script]
    env = os.environ.copy()
    if args.host_lib != "-":
        env["LD_LIBRARY_PATH"] = args.host_lib
    os.execve(args.proot, command, env)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="verb", required=True)
    conf = sub.add_parser("configure")
    for name in ("images", "proot", "out"):
        conf.add_argument("--"+name, required=True)
    conf.add_argument("--host-lib", help="Optional host-side library directory required by PRoot")
    task = sub.add_parser("task")
    for name in ("images", "proot", "host_lib", "image", "host_dir", "guest_dir", "job_shell", "script"):
        task.add_argument(name)
    args = cli.parse_args()
    if args.verb == "configure":
        configure(args)
    else:
        run_task(args)


if __name__ == "__main__":
    main()
