#!/usr/bin/env python3
"""Qualify original Peakachu through the packaged entry on verified human GM12878 inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

SEED=4703
PIC="e4872336b6be101bf736c0f7f8ca5f074ed86e8eeae15a49af3059dfdd17e3d7"
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for v in iter(lambda:f.read(1<<20),b""):h.update(v)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--python",type=Path,required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--map",type=Path,required=True);p.add_argument("--labels",type=Path,required=True)
    p.add_argument("--model",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); jar=a.jar.resolve(); matrix=a.map.resolve();labels=a.labels.resolve();model=a.model.resolve()
    if sha(model)!=PIC:p.error("Supply the pinned GM12878 2-billion 10-kb w6 original model")
    work=a.out.resolve();work.mkdir(parents=True,exist_ok=False)
    py=str(a.python.absolute())
    binpath=str(a.python.absolute().parent/"peakachu")
    def run(name,cmd,expected=0):
        with (work/(name+".log")).open("w",encoding="utf8") as f:
            r=subprocess.run(list(map(str,cmd)),cwd=work,stdout=f,stderr=subprocess.STDOUT)
        if r.returncode!=expected:raise RuntimeError(name+" returned "+str(r.returncode)+"; inspect "+str(work/(name+".log")))
    def adapter(name,op,args,expected=0):
        out=work/name
        run(name,[a.java,"-jar",jar,"peakachu",op+"-original","--python",py,*args,"--out",out],expected)
        return out
    def same(label,original,wrapped):
        if original.read_bytes()!=wrapped.read_bytes():raise ValueError(label+" outputs differ")
        return {"rows":sum(1 for _ in original.open()),"byte_identical":True,"sha256":sha(original)}
    evidence={}
    for weight in ("weight","raw"):
        ours=adapter("pkg-score-"+weight,"score",["--map",matrix,"--chromosome","chr21","--resolution","10000","--model",model,"--weight",weight,"--minimum-prob","0.85"])
        raw=work/("direct-score-"+weight+".bedpe")
        run("ref-score-"+weight,[binpath,"score_chromosome","-p",matrix,"-r",10000,"-C","chr21","-m",model,"--clr-weight-name",weight,"--minimum-prob",.85,"-O",raw])
        evidence["score-"+weight]=same(weight,raw,ours/"scores.bedpe")
        for cutoff in (.85,.90,.95):
            label=weight+"-"+str(cutoff)
            ref=work/("ref-pool-"+label+".bedpe")
            run("ref-pool-"+label,[binpath,"pool","-i",raw,"-r",10000,"-t",cutoff,"-o",ref])
            out=adapter("pkg-pool-"+label,"pool",["--scores",ours/"scores.bedpe","--resolution",10000,"--threshold",cutoff])
            evidence["pool-"+label]=same(label,ref,out/"loops.bedpe")
    dep=adapter("pkg-depth","depth",["--map",matrix,"--min-distance",50000])
    run("ref-depth",[binpath,"depth","-p",matrix,"--min-dis",50000])
    evidence["depth"]=same("depth",work/"ref-depth.log",dep/"command.log")
    evidence["depth"]["read_depth_summary"]=(dep/"depth.tsv").read_text().splitlines()
    seeded="import runpy,sys,numpy,random; numpy.random.seed(4703);random.seed(4703);sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')"
    direct=work/"ref-trained"
    run("ref-training",[py,"-I","-B","-c",seeded,binpath,"train","-r",10000,"-p",matrix,"--clr-weight-name","weight","-w",5,"--nproc",1,"-b",labels,"-O",direct])
    trained=adapter("pkg-training","train",["--map",matrix,"--positives",labels,"--resolution",10000,"--weight","weight","--width",5,"--nproc",1,"--seed",SEED])
    original_models=sorted(direct.glob("*.pkl"))
    assert [x.name for x in original_models]==sorted(x.name for x in (trained/"models").glob("*.pkl"))
    assert [x.stem for x in original_models]==["chr19","chr21","chr22"]
    # Only model files created in this scoped run are compared or loaded.
    checks={}
    for f in original_models:
        dig=sha(f);other=sha(trained/"models"/f.name)
        if dig!=other:raise ValueError("Seeded original forest binary differs for "+f.name)
        checks[f.stem]=dig
    evidence["seeded_training"]={"seed":SEED,"nproc":1,"models_sha256":checks,"byte_identical":True}
    own=trained/"models/chr21.pkl"
    held=adapter("pkg-trained-scores","score",["--map",matrix,"--resolution",10000,"--chromosome","chr21","--model",own,
        "--trusted-model-sha256",checks["chr21"],"--weight","weight","--minimum-prob",.85])
    direct_scores=work/"ref-trained-scores.bedpe"
    run("ref-trained-scores",[binpath,"score_chromosome","-p",matrix,"-r",10000,"-C","chr21","-m",direct/"chr21.pkl","--clr-weight-name","weight","--minimum-prob",.85,"-O",direct_scores])
    evidence["trained_scores"]=same("held-out",direct_scores,held/"scores.bedpe")
    std=["--map",matrix,"--resolution",10000,"--chromosome","chr21","--model",model]
    empty=adapter("empty-scores","score",[*std,"--minimum-prob",1,"--upper",15])
    assert not (empty/"scores.bedpe").read_bytes() and "retained zero records" in (empty/"WARNINGS.md").read_text()
    evidence["strict_score_at_one"]="PASS0 with empty file and warning"
    for name,op,args,expected in [
        ("unauthenticated","score",["--map",matrix,"--resolution",10000,"--chromosome","chr21","--model",own],2),
        ("digest-mismatch","score",[*std,"--trusted-model-sha256","0"*64],2),
        ("wrong-resolution","score",["--map",matrix,"--resolution",5000,"--chromosome","chr21","--model",model],2)]:
        bad=adapter(name,op,args,expected)
        assert (bad/"WARNINGS.md").is_file() and not (bad/"scores.bedpe").exists()
        evidence[name]=expected
    absent=work/"missing-runtime"
    run("missing-runtime",[a.java,"-jar",jar,"peakachu","pool-original","--python",work/"absent-python","--scores",work/"direct-score-weight.bedpe","--resolution",10000,"--out",absent],3)
    assert "install_original.py" in (absent/"WARNINGS.md").read_text() and not (absent/"loops.bedpe").exists()
    evidence["missing_runtime"]=3
    rpt={"jar_sha256":sha(jar),"runtime":(dep/"runtime.tsv").read_text().splitlines(),"map_sha256":sha(matrix),
         "labels_sha256":sha(labels),"official_model_sha256":PIC,"results":evidence}
    (work/"qualification.json").write_text(json.dumps(rpt,indent=2)+"\n",encoding="utf8")
    print(json.dumps(evidence))
if __name__=="__main__":main()
