"""Run the original ten Arabidopsis figure recipes and three format checks on a common set of immutable inputs."""
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import shlex
import subprocess
import time

FILES = ("--sr", "--bp", "--genomes", "--cfg", "--markers", "--tracks", "--chrord", "--chrname")


def cases(assets):
    recipes = {}
    for line in (assets / "plotsr.sh").read_text().splitlines():
        if line.startswith("plotsr "):
            flags = shlex.split(line)[1:]
            index = flags.index("-o")
            name = flags[index+1]
            del flags[index:index+2]
            recipes[name] = ("pdf",flags)
    if list(recipes)!=["R"+str(i) for i in range(1,11)]:
        raise ValueError("Unexpected release scripts")
    for name, form, original in [("readme","png","R1"),("region-png","png","R5"),("region-svg","svg","R5")]:
        recipes[name]=(form,recipes[original][1][:])
    return recipes


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--assets", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--python", type=Path, required=True)
    cli.add_argument("--jar", type=Path)
    cli.add_argument("--workers", type=int, default=2)
    cli.add_argument("--cases", nargs="+")
    args=cli.parse_args()
    assets,out=args.assets.resolve(),args.out.resolve()
    out.mkdir(exist_ok=True)
    recipes=cases(assets)
    selected=args.cases or list(recipes)
    def run(name):
        ext,flags=recipes[name]
        flags=flags[:]
        for i,item in enumerate(flags):
            if item in FILES:
                flags[i+1]=str(assets/flags[i+1])
        destination=out/name
        destination.mkdir()
        if args.jar:
            cmd=["java","-jar",str(args.jar.resolve()),"plotsr","render","--python",str(args.python),"--format",ext,
                 "--out",str(destination/"package"),*flags]
            output=destination/"package"/("plot."+ext)
        else:
            output=destination/("plot."+ext)
            cmd=[str(args.python.with_name("plotsr")),*flags,"-b","agg","--lf",str(destination/"plotsr.log"),"-o",str(output)]
        config=destination/"mplconfig"
        config.mkdir()
        env=dict(os.environ,MPLBACKEND="Agg",MPLCONFIGDIR=str(config),SOURCE_DATE_EPOCH="1609459200",
                 PYTHONHASHSEED="0",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
        start=time.monotonic()
        with (destination/"console.log").open("xb") as log:
            process=subprocess.run(cmd,cwd=assets,stdout=log,stderr=subprocess.STDOUT,env=env)
        ok=process.returncode==0 and output.is_file() and output.stat().st_size>0
        row=dict(name=name,format=ext,exit=process.returncode,figure_exists=output.is_file(),status="PASS" if ok else "FAIL",
                 seconds=round(time.monotonic()-start,2))
        (destination/"result.json").write_text(json.dumps(row)+"\n")
        print(json.dumps(row),flush=True)
        return ok
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        outcomes=list(pool.map(run,selected))
    if not all(outcomes):
        raise SystemExit("Some original or packaged cases failed. Inspect per-case result.json, console.log and plotsr.log.")


if __name__=="__main__":
    main()
