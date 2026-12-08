"""Run historical IBIS on deposited human genotypes with documented original command lines."""
from pathlib import Path
import subprocess,sys
SENSITIVE=["-2","-hbd","-printCoef","-mL","2","-mt","128","-mL2","0.5","-mt2","64","-er2","0.012"]
PROFILES={
    "default": ("observed/cohort",[]),
    "extended": ("observed/cohort",["-2","-hbd","-printCoef"]),
    "binary": ("observed/cohort",["-2","-hbd","-printCoef","-bin"]),
    "parallel": ("observed/cohort",["-2","-hbd","-printCoef","-t","2","-gzip"]),
    "four-cm": ("observed/cohort",["-mL","4","-mt","250","-er","0.008","-2","-mL2","3","-mt2","200","-er2","0.004","-hbd","-mLH","4","-mtH","250","-erH","0.005","-noFamID","-chr","1"]),
    "empty": ("observed/cohort",["-mL","400"]),
    "sensitive": ("observed/cohort",SENSITIVE),
    "sensitive-binary": ("observed/cohort",[*SENSITIVE,"-bin"]),
    "physical-fallback": ("observed/autosomes",[]),
    "large-source": ("large/cohort",["-2","-hbd","-printCoef","-noFamID"]),
}
def main(work):
    tool=Path.home()/".local/opt/omicsmatic/ibis/1.20.9/bin/ibis"
    for name,(panel,args) in PROFILES.items():
        out=work/"direct"/name
        out.mkdir(parents=True,exist_ok=True)
        with (out/"run.log").open("w") as log:
            subprocess.run([str(tool),"-b",str(work/panel),"-o",str(out/"ibis"),*args],stdout=log,stderr=subprocess.STDOUT,check=True)
if __name__=="__main__": main(Path(sys.argv[1]).resolve())
