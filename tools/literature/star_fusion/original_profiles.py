"""Run tagged upstream calls and equivalent packaged calls on public measured tumor RNA."""
import argparse,os,subprocess
from pathlib import Path
RUNTIME=Path.home()/".local/opt/omicsmatic/star-fusion/1.10.1"
SAMPLES={"mcf7":"MCF7f","bt474":"BT474f","k562":"K562f","skbr3":"SKBR3f"}
def call(a,name,options):
    out=a.output/name
    if a.jar:
        cmd=["java","-jar",str(a.jar),"star-fusion","original","--out",str(out),"--star-fusion",str(RUNTIME/"bin/star-fusion"),"--genome-lib",str(a.ref),"--threads","2"]
        for k,v in options:cmd.extend(["--"+k,str(v)])
    else:
        cmd=[str(RUNTIME/"bin/star-fusion"),"--genome_lib_dir",str(a.ref),"--CPU","2","-O",str(out)]
        names={"left":"--left_fq","right":"--right_fq","junctions":"-J","min-ffpm":"--min_FFPM","no-annotation-filter":"--no_annotation_filter",
               "examine-coding-effect":"--examine_coding_effect","inspector":"--FusionInspector","max-mate-distance":"--STAR_max_mate_dist"}
        for k,v in options:
            cmd.append(names[k])
            if k not in ("no-annotation-filter","examine-coding-effect"):cmd.append(str(v))
    with (a.output/(name+".log")).open("w") as log:
        result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=7200)
    print(name,result.returncode,flush=True)
    result.check_returncode()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True);p.add_argument("--ref",type=Path,required=True);p.add_argument("--jar",type=Path)
    p.add_argument("--direct",type=Path,required=True,help="ground-truth aligned junctions for the junction replay")
    p.add_argument("profiles",nargs="+");a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    for name in a.profiles:
        if name in SAMPLES:
            base=RUNTIME/"testing/data"
            opts=[("left",base/(SAMPLES[name]+"_1.fq.gz")),("right",base/(SAMPLES[name]+"_2.fq.gz"))]
            if name=="bt474":opts.append(("examine-coding-effect","true"))
        else:
            junction=a.direct/"mcf7/Chimeric.out.junction"
            opts=[("junctions",junction)]
            if name=="empty":opts.append(("min-ffpm","1000001"))
            elif name=="permissive":opts.extend([("no-annotation-filter","true"),("min-ffpm","0")])
            elif name in ("inspect","validate","validate-empty"):
                mode="validate" if name=="validate-empty" else name
                opts.extend([("left",RUNTIME/"testing/data/MCF7f_1.fq.gz"),("right",RUNTIME/"testing/data/MCF7f_2.fq.gz"),("inspector",mode)])
                if name=="validate-empty":opts.append(("min-ffpm","1000001"))
            elif name!="junctions":raise ValueError(name)
        call(a,name,opts)
if __name__=="__main__":main()
