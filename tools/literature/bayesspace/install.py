"""Install the qualified Linux BayesSpace 1.5.1 stack privately under a user-selected prefix."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import urllib.request

MAMBA = ("https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-0/micromamba-linux-64",
         "701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd")
PACKAGE = ("https://codeload.github.com/edward130603/BayesSpace/tar.gz/cd2c155f457b3bf05986b2961fa8f4d2937769fe",
           "42dd84a741f861fbc2309d94a846789c970b792eaa72e25280a069a9e8093651")
GENOME_DATA = ("https://bioconductor.org/packages/3.18/data/annotation/src/contrib/GenomeInfoDbData_1.2.11.tar.gz",
              "311fe287842e6161f24fc1faaa824a6d5ce88afcbf4c0203f5e309456e667bc2")


def download(pin, dest):
    with urllib.request.urlopen(pin[0],timeout=120) as remote:
        data = remote.read()
    if hashlib.sha256(data).hexdigest() != pin[1]:
        raise ValueError("Download SHA-256 mismatch for " + pin[0])
    with dest.open("xb") as f:
        f.write(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--allow-install", action="store_true")
    args = p.parse_args()
    prefix, report = args.prefix.resolve(), args.report.resolve()
    report.mkdir(parents=True,exist_ok=False)
    r = prefix/"runtime"/"bin"/"Rscript"
    lib = prefix/"lib"
    env = dict(os.environ, R_LIBS_USER=str(lib), MAMBA_ROOT_PREFIX=str(prefix/"mamba"),
               CONDA_PKGS_DIRS=str(prefix/"mamba"/"pkgs"),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MAKEFLAGS="-j2")
    check = [r,"--vanilla","-e",'stopifnot(packageVersion("BayesSpace")=="1.5.1",packageVersion("xgboost")=="1.7.6.1",packageVersion("harmony")=="1.2.3");suppressPackageStartupMessages(library(BayesSpace));cat(find.package("BayesSpace"))']
    try:
        if (platform.system(),platform.machine()) != ("Linux","x86_64"):
            raise ValueError("The supplied runtime lock requires x86-64 Linux.")
        with (report/"install.log").open("w") as log:
            if not (lib/"BayesSpace"/"DESCRIPTION").is_file():
                if not args.allow_install:
                    raise ValueError("No qualified installation at the requested prefix.")
                prefix.mkdir(parents=True,exist_ok=False)
                mamba, archive = prefix/"micromamba", prefix/"source.tar.gz"
                download(MAMBA,mamba)
                mamba.chmod(0o700)
                download(PACKAGE,archive)
                lock = Path(__file__).with_name("linux-64.lock")
                subprocess.run([mamba,"create","-y","--no-rc","-p",prefix/"runtime","-f",lock],
                               env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
                lib.mkdir()
                # The explicit transaction can link the data recipe before its yq helper.
                # Install the verified data archive before loading SummarizedExperiment.
                genome_data = prefix/"GenomeInfoDbData_1.2.11.tar.gz"
                # Use the HTTPS downloader supplied with the locked Bioconda stack.
                subprocess.run([prefix/"runtime"/"bin"/"curl","--fail","--location","--silent","--show-error",
                                "--retry","2","--max-time","120",GENOME_DATA[0],"--output",genome_data],
                               env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
                if hashlib.sha256(genome_data.read_bytes()).hexdigest() != GENOME_DATA[1]:
                    raise ValueError("GenomeInfoDbData archive checksum mismatch")
                subprocess.run([mamba,"run","-p",prefix/"runtime","R","CMD","INSTALL","--library="+str(lib),genome_data],
                               env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
                subprocess.run([mamba,"run","-p",prefix/"runtime","R","CMD","INSTALL","--library="+str(lib),archive],
                               env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
            result = subprocess.run(check,env=env,stdout=subprocess.PIPE,stderr=log,check=True,text=True)
            if Path(result.stdout.strip()).resolve() != lib/"BayesSpace":
                raise ValueError("Unexpected BayesSpace package location")
        code = 0
        data = dict(status="available",rscript=str(r),library=str(lib))
        note = "Use the rscript and library paths in dependency-status.json."
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        code = 3
        data = dict(status="skipped-dependency-unavailable",issue=str(exc))
        note = "Analysis skipped. Check install.log, network and disk space. Use --allow-install with a new writable prefix on supported Linux, or supply an existing compatible private R library."
    (report/"dependency-status.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")
    (report/"WARNINGS.md").write_text("# BayesSpace "+data["status"]+"\n\n"+data.get("issue","")+"\n"+note+"\n",encoding="utf8")
    print(note, file=sys.stderr)
    return code


if __name__=="__main__":
    raise SystemExit(main())
