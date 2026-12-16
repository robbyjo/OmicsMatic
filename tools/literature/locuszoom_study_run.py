"""Run the direct 1.4 and both packaged plot routes on all three study panels."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def run(args):
    p=args.stage.resolve()
    for name,info in json.loads((p/"panels"/"panels.json").read_text()).items():
        d=p/"panels"/name
        start,end=map(str,info["bounds"])
        region=f"1:{start}-{end}"
        db=p/"stock-databases"/(name+".db")
        if not db.is_file():
            db.parent.mkdir(exist_ok=True)
            builder=Path(__file__).with_name("locuszoom_original_database.py")
            subprocess.run([sys.executable,str(builder),"--markers",str(d/"markers.tsv"),"--refflat",
                            str(args.refflat),"--region",region,"--out",str(db)],check=True)
        work=p/"direct"/name
        work.mkdir(parents=True,exist_ok=False)
        with (work/"console.log").open("w") as log:
            subprocess.run([str(args.python2),str(args.executable),"--metal",str(d/"metal.tsv"),
                            "--db",str(db),"--build","hg19","--chr","1","--start",start,"--end",end,
                            "--refsnp",info["rsid"],"--no-date","--no-cleanup","--no-ld"],
                           cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True)
        cli=["java","-jar",str(args.jar),"locuszoom"]
        subprocess.run(cli+["plot","--input",str(d/"region.tsv"),"--build","hg19","--region",region,
                            "--lead",info["lead"],"--out",str(p/"native"/name),"--no-config","--no-log"],check=True)
        subprocess.run(cli+["plot-original","--input",str(d/"metal.tsv"),"--database",str(db),"--build","hg19",
                            "--region","chr"+region,"--lead",info["rsid"],"--executable",str(args.executable),
                            "--python",str(args.python2),"--out",str(p/"packaged-original"/name),"--no-config","--no-log"],check=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("stage","jar","executable","python2","refflat"):
        parser.add_argument("--"+key,required=True,type=Path)
    run(parser.parse_args())
