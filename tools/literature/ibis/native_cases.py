"""Prepare matched release inputs and run exact IBIS v1.20.9 cases and controlled perturbations."""
import argparse,json,subprocess
from pathlib import Path
import numpy as np

def original(root,tool,c):
    d=root/"direct"/c["name"];d.mkdir(parents=True)
    cmd=[str(tool),"-bfile",c["bfile"],"-noFamID","-f",str(d/"ibis")]
    keymap={"min-cm":"-min_l","min-cm2":"-min_l2","min-cm-hbd":"-min_lH","min-markers":"-mt","min-markers2":"-mt2","min-markers-hbd":"-mtH","error-rate":"-er","error-rate2":"-er2","error-rate-hbd":"-erH","max-gap-cm":"-maxDist","chromosome":"-chr"}
    for k,v in c["options"].items():
        if k in ("hbd","ibd2","no-convert"):
            if v:cmd.append({"hbd":"-hbd","ibd2":"-2","no-convert":"-noConvert"}[k])
        else:cmd.extend([keymap[k],str(v)])
    with (d/"execution.log").open("w") as log:
        run=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
    assert run.returncode==0 and (d/"ibis.seg").is_file(),c
    print(c["name"],(d/"ibis.seg").stat().st_size,flush=True)

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--work",type=Path,required=True);a.add_argument("--ibis",type=Path,required=True);p=a.parse_args()
    root=p.work
    cases=[]
    plus={"ibd2":True,"hbd":True}
    def add(name,prefix,options):cases.append(dict(name=name,bfile=str(prefix),options=options))
    for pop in ("CEU","FIN"):
        path=root/pop;prefix=path/"genotypes";panel=path/"mapped"
        # Two leading map zeros followed by a positive value trigger the documented genetio fallback failure.
        # Analyze the common mapped interval starting at the first positive genetic position.
        with prefix.with_suffix(".bim").open() as f: first=next(int(r[3]) for line in f if float((r:=line.split())[2])>0)
        subprocess.run(["plink2","--bfile",str(prefix),"--chr","22","--from-bp",str(first),"--make-bed","--threads","2","--out",str(panel)],check=True,stdout=subprocess.DEVNULL)
        for label,options in (("ibd1",{}),("all",plus),("sensitive",dict(plus,**{"min-cm":2,"min-cm2":1,"min-markers":200,"min-markers2":100})),
                              ("gap",dict(plus,**{"max-gap-cm":.006})),):
            add(pop.lower()+"-"+label,panel,options)
    armenia=root/"armenian/cohort"
    add("armenian-ibd1",armenia,{})
    add("armenian-all",armenia,plus)
    add("armenian-chr17",armenia,dict(plus,chromosome="17"))
    add("armenian-sensitive",armenia,dict(plus,**{"min-cm":2,"min-markers":128,"min-cm2":.5,"min-markers2":64,"error-rate2":.012}))
    # Construct labelled positive controls from actual same-marker measured FIN genotypes.
    # Extended shared genotypes and introduced missing/errors are controlled rather than observed relationships.
    path=root/"controlled-segments";path.mkdir();panel=root/"FIN/mapped";target=path/"panel"
    ids=panel.with_suffix(".fam").read_text().splitlines();width=(len(ids)+3)//4
    bim=panel.with_suffix(".bim").read_text().splitlines()[:8195]
    data=np.fromfile(panel.with_suffix(".bed"),dtype=np.uint8,offset=3,count=width*len(bim)).reshape(len(bim),width)
    gt=np.array([data[:,i//4]>>(2*(i%4))&3 for i in range(8)]).T.copy()
    gt[640:3200,1]=gt[640:3200,0];gt[4096:7040,3]=gt[4096:7040,2]
    # Introduce typed diploid heterozygous flanks, missing values and discordances.
    gt[128:640,1]=2;gt[3200:3712,1]=2;gt[1234:1240,0]=1;gt[6016,3]=gt[6015,3]
    gt[1024:3008,4]=0;gt[1300,4]=2
    raw=np.zeros((len(bim),2),dtype=np.uint8)
    for i in range(8):raw[:,i//4]|=gt[:,i]<<(2*(i%4))
    target.with_suffix(".bed").write_bytes(bytes([108,27,1])+raw.tobytes())
    target.with_suffix(".fam").write_text("".join(f"CTRL C{i} 0 0 0 -9\n" for i in range(8)))
    target.with_suffix(".bim").write_text("\n".join(bim)+"\n")
    add("measured-background-control",target,dict(plus,**{"min-cm":.02,"min-cm2":.02,"min-cm-hbd":.02,"min-markers":128,"min-markers2":128,"min-markers-hbd":128,"no-convert":True}))
    (root/"native-cases.json").write_text(json.dumps(cases,indent=2)+"\n")
    for c in cases:original(root,p.ibis,c)

if __name__=="__main__":main()
