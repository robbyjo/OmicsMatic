"""Run original MiXeR 1.3 on two real disorder GWAS and two upstream chromosome 21 pruning replicates."""
import argparse
import concurrent.futures
import json
import os
import subprocess
import time
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("runtime", "ld", "adhd", "an", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--reps", type=int, nargs="+", default=[1, 2])
    args = parser.parse_args()
    if args.threads < 1 or len(set(args.reps)) != len(args.reps):
        parser.error("Require positive threads and distinct pruning replicates.")
    args.out = args.out.resolve()
    args.runtime = args.runtime.resolve()
    args.ld = args.ld.resolve()
    args.out.mkdir(mode=0o700, parents=True, exist_ok=False)
    traits = {"ADHD": args.adhd.resolve(), "AN": args.an.resolve()}
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    base = [str(args.runtime/"bin/python"), str(args.runtime/"precimed/mixer.py")]
    common = ["--lib", str(args.runtime/"lib/libbgmg.so"), "--chr2use", "21", "--seed", "123",
              "--threads", str(args.threads), "--bim-file", str(args.ld/"1000G.EUR.QC.@.bim"),
              "--ld-file", str(args.ld/"1000G.EUR.QC.@.run4.ld")]

    def replicate(rep):
        work = args.out/f"rep{rep}"
        work.mkdir(mode=0o700)
        extract = ["--extract", str(args.ld/f"1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep{rep}.snps")]
        def run(command, label, extra):
            before = time.monotonic()
            prefix = work/(label+"."+command)
            cmd = base+[command]+common+extra+["--out", str(prefix)]
            with (work/(label+"."+command+".console")).open("x") as output:
                proc = subprocess.run(cmd, cwd=work, env=env, stdout=output, stderr=subprocess.STDOUT)
            record = dict(command=cmd, exit=proc.returncode, elapsed_seconds=time.monotonic()-before)
            (work/(label+"."+command+".receipt")).write_text(json.dumps(record, indent=2)+"\n")
            if proc.returncode or not Path(str(prefix)+".json").is_file():
                raise RuntimeError(f"{label}.{command} replicate {rep} failed, see {prefix}.console")
            return Path(str(prefix)+".json")
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
            fit = {label:pool.submit(run, "fit1", label, extract+["--trait1-file", str(path)])
                   for label,path in traits.items()}
            params = {label:job.result() for label,job in fit.items()}
            tests = [pool.submit(run, "test1", label, ["--trait1-file", str(traits[label]), "--load-params", str(par)])
                     for label,par in params.items()]
            pair = ["--trait1-file", str(traits["ADHD"]), "--trait2-file", str(traits["AN"])]
            both = run("fit2", "ADHD_AN", extract+pair+["--trait1-params", str(params["ADHD"]),
                                                        "--trait2-params", str(params["AN"])])
            run("test2", "ADHD_AN", pair+["--load-params", str(both)])
            for job in tests:
                job.result()

    with concurrent.futures.ThreadPoolExecutor(max_workers=min(len(args.reps), 2)) as pool:
        list(pool.map(replicate, args.reps))


if __name__ == "__main__":
    main()
