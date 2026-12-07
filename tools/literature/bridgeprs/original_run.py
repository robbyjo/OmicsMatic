"""Run both trait modes of the original publication-era BridgePRS full driver."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runtime", type=Path, required=True)
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--trait", choices=["continuous", "binary"], required=True)
    ap.add_argument("--release", choices=["0.1", "2023-11-13"], default="0.1")
    ap.add_argument("--cores", type=int, default=2)
    ap.add_argument("--seed", type=int, default=25176)
    args = ap.parse_args()
    out, rt, data = args.out.resolve(), args.runtime.resolve(), args.data.resolve()
    out.mkdir(parents=True, exist_ok=False)
    shim = out / "seeded-bin"
    shim.mkdir()
    # Preserve commandArgs(trailingOnly=TRUE) for the original optparse calls.
    wrapper = shim / "Rscript"
    wrapper.write_text("#!/bin/bash\nset -eu\n[[ $1 == --vanilla ]]\nshift\n"
                       "export BRIDGE_ORIGINAL_SCRIPT=$1\nshift\n"
                       "exec /usr/bin/Rscript --vanilla -e "
                       + shlex.quote(f'set.seed({args.seed}); source(Sys.getenv("BRIDGE_ORIGINAL_SCRIPT"), local=.GlobalEnv)') +
                       ' "$@"\n')
    wrapper.chmod(0o700)
    env = dict(os.environ, PATH=f"{shim}:{rt}/bin:{os.environ['PATH']}", R_LIBS_USER=str(rt / "Rlib"),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    binary = args.trait == "binary"
    opts = dict(strand_check=1, outdir=out/"analysis", by_chr=1, by_chr_sumstats=".glm.linear.gz",
                pop1="EUR", pop2="AFR", fst=.15, sumstats_snpID="ID", sumstats_p="P",
                sumstats_beta="BETA", sumstats_allele1="ALT", sumstats_allele0="REF",
                sumstats_n="OBS_CT", sumstats_se="SE", sumstats_frq="A1_FREQ",
                pheno_name="y.binary" if binary else "y", binary=int(binary), n_cores=args.cores)
    for i, label in enumerate(["eur", "afr"], 1):
        prefix = f"pop{i}_"
        for field, filename in dict(sumstats=f"sumstats/{label}.chr", qc_snplist="sumstats/qc_snplist3.txt",
                                    bfile="bfiles/chr", test_data=f"{label}_test.dat",
                                    ld_bfile="bfiles/chr", ld_ids=f"{label}_ids.txt").items():
            opts[prefix+field] = data/filename
    opts["pop2_valid_data"] = data/"afr_valid.dat"
    cmd = ["bash", str(rt/"src/Bash/BridgePRS.sh")]
    if args.release == "0.1":
        # The immutable 0.1 driver resolves the R sources relative to its HOME.
        home = out / "driver-home"
        home.mkdir()
        (home / "BridgePRS").symlink_to(rt, target_is_directory=True)
        env["HOME"] = str(home)
    else:
        cmd.append(str(rt/"src/Rscripts"))
    for k, v in opts.items():
        cmd.extend(["--"+k, str(v)])
    (out/"command.json").write_text(json.dumps(cmd, indent=2)+"\n")
    with (out/"driver.log").open("wb") as log:
        run = subprocess.run(cmd, env=env, cwd=out, stdout=log, stderr=subprocess.STDOUT)
    (out/"exit.txt").write_text(str(run.returncode)+"\n")
    raise SystemExit(run.returncode)


if __name__ == "__main__":
    main()
