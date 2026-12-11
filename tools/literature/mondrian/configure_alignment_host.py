"""Configure a local Cromwell SFS backend for the original, relocated Mondrian alignment image."""
import argparse
import os
import shlex
import ssl
from pathlib import Path


def write_executable(path, source):
    path.write_text("#!/bin/sh\nset -eu\n" + source + "\n", encoding="utf-8")
    path.chmod(0o700)


def configure(rootfs, out, ca_bundle):
    rootfs = rootfs.resolve(strict=True)
    ca_bundle = ca_bundle.resolve(strict=True)
    if not ca_bundle.is_file():
        raise ValueError("Supply a readable PEM certificate authority bundle")
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    bin_dir = out / "bin"
    bin_dir.mkdir()
    base = rootfs / "opt/conda"
    trim = base / "envs/trimgalore"
    igv = base / "envs/igvtools"
    rhome = trim / "lib/R"
    for item in (base/"bin/python", trim/"bin/python", rhome/"bin/exec/R", igv/"bin/igvtools"):
        if not item.is_file():
            raise ValueError("Missing original alignment image program " + str(item))
    for env in (igv, trim, base):
        for program in (env / "bin").iterdir():
            if not program.is_file():
                continue
            with program.open("rb") as source:
                head = source.read(330)
            if not head.startswith(b"#!"):
                continue
            shebang = head.partition(b"\n")[0]
            if (shebang.startswith(b"#!/opt/conda") and b"python" in shebang) or (
                    shebang == b"#!/bin/sh" and b'/bin/python "$0" "$@"' in head):
                write_executable(bin_dir/program.name,
                                 "exec " + shlex.join([str(env/"bin/python"),str(program)]) + ' "$@"')
    r_env = {"R_HOME":rhome, "R_SHARE_DIR":rhome/"share", "R_INCLUDE_DIR":rhome/"include",
             "R_DOC_DIR":rhome/"doc", "R_LIBS":rhome/"library",
             "LD_LIBRARY_PATH":str(rhome/"lib") + ":" + str(trim/"lib")}
    exports = "\n".join("export " + k + "=" + shlex.quote(str(v)) for k,v in r_env.items())
    r = shlex.quote(str(rhome/"bin/exec/R"))
    write_executable(bin_dir/"Rscript", exports + "\n" +
                     'case "$1" in -e) exec ' + r + ' --no-echo --no-restore "$@";; esac\n' +
                     'file=$1\nshift\nexec ' + r + ' --no-echo --no-restore --file="$file" --args "$@"')
    runner = out / "run-task"
    program_path = os.pathsep.join(map(str,(bin_dir,base/"bin",trim/"bin",igv/"bin","/usr/bin","/bin")))
    write_executable(runner, "export PATH=" + shlex.quote(program_path)
                     + "\nexport CURL_CA_BUNDLE=" + shlex.quote(str(ca_bundle))
                     + " SSL_CERT_FILE=" + shlex.quote(str(ca_bundle))
                     + "\nexport LANG=C.UTF-8 LC_ALL=C.UTF-8 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1"
                     + '\nexec /bin/bash "$@"')
    config = out / "backend.conf"
    config.write_text('''include required(classpath("application"))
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
      runtime-attributes = """Int? cpu
String? walltime"""
      submit = """''' + shlex.quote(str(runner)) + ' "\u0024{script}""""\n    }\n  }\n}\n', encoding="utf-8")
    return config


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rootfs", type=Path, required=True, help="Unpacked quay.io/mondrianscwgs/alignment v0.0.93 image rootfs")
    ap.add_argument("--out", type=Path, required=True, help="New local directory for launchers and backend.conf")
    ap.add_argument("--ca-bundle", type=Path, help="PEM CA bundle trusted by the host for the NCBI assembly lookup")
    args = ap.parse_args()
    trust = args.ca_bundle or ssl.get_default_verify_paths().cafile
    if not trust:
        ap.error("Supply --ca-bundle or configure a system certificate authority bundle")
    print(configure(args.rootfs,args.out,Path(trust)))
