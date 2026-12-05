"""Run the original upstream CELLECT 1.3.0 Snakemake workflow on reconstructed KOBS data."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import yaml


def run(runtime, reference, specificity, sumstats, snakemake, conda, work, cores, cohort):
    runtime, reference, specificity, sumstats, snakemake, conda, work = (
        x.resolve() for x in (runtime, reference, specificity, sumstats, snakemake, conda, work))
    if subprocess.check_output([str(snakemake), "--version"], text=True).strip() != "5.4.5":
        raise ValueError("Use the original workflow's recommended Snakemake 5.4.5")
    work.mkdir(parents=True, exist_ok=False)
    source = work / "source"
    shutil.copytree(runtime / "CELLECT", source)
    ldsc = work / "ldsc"
    shutil.copytree(runtime / "ldsc", ldsc)
    (ldsc/"ldsc.py").chmod(0o700)
    cfg = yaml.safe_load((source / "config.yml").read_text())
    cfg.update(BASE_OUTPUT_DIR=str(work/"analysis"),
               SPECIFICITY_INPUT=[{"id": cohort, "path": str(specificity)}],
               GWAS_SUMSTATS=[{"id": "PulitWHRadjBMI", "path": str(sumstats)}],
               GENE_COORD_FILE=str(reference/"data/shared/gene_coordinates.GRCh37.ensembl_v91.txt"))
    cfg["ANALYSIS_TYPE"].update(prioritization=True, conditional=False, heritability=False,
                                heritability_intervals=False)
    cfg["LDSC_CONST"].update(DATA_DIR=str(reference/"data/ldsc"), LDSC_DIR=str(ldsc), NUMPY_CORES=1)
    config = work / "p192.yml"
    config.write_text(yaml.safe_dump(cfg, default_flow_style=False))
    envdir = work/"conda-envs"
    envdir.mkdir()
    # Snakemake 5.4.5 uses the real prefix plus definition bytes for the cache path.
    # Reuse the independently installed and version-checked scientific environments.
    for name, env in (("cellectpy27.yml", "ldsc-python"), ("cellectpy3.yml", "annotation-python")):
        key = hashlib.md5(os.fsencode(envdir) + (source/"envs"/name).read_bytes()).hexdigest()
        (envdir/key).symlink_to(runtime/env, target_is_directory=True)
    cmd = [str(snakemake), "--use-conda", "--conda-prefix", str(envdir), "-j", str(cores),
           "--notemp", "-s", "cellect-ldsc.snakefile", "--configfile", str(config)]
    env = dict(os.environ, PATH=os.pathsep.join([str(runtime/"annotation-python/bin"),
               str(conda.parent), os.environ["PATH"]]), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", TMPDIR=str(work/"temp"))
    (work/"temp").mkdir()
    (work/"launch.json").write_text(json.dumps({"command": cmd, "snakemake": "5.4.5", "cores": cores}, indent=2)+"\n")
    with (work/"snakemake.log").open("x") as log:
        subprocess.run(cmd, cwd=source, stdout=log, stderr=subprocess.STDOUT, check=True, env=env)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("runtime", "reference", "specificity", "sumstats", "snakemake", "conda", "work"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--cores", type=int, default=8)
    p.add_argument("--cohort", choices=("KOBS", "CRYO", "RYSA"), default="KOBS")
    run(**vars(p.parse_args()))
