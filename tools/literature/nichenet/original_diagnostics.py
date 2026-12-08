"""Verify typed missing/invalid data, empty links, constant predictions, and response multiplicity."""
import csv,gzip,json,subprocess,sys
from pathlib import Path
from original_install import PREFIX,digest,save
from original_qualify import command,compare_table

def main(r,jar):
    inp=r/"input/monocytes"; di=r/"control-inputs";di.mkdir(exist_ok=True)
    d=r/("diagnostic-"+digest(jar)[:12]);d.mkdir(exist_ok=True)
    # Actual gene symbols and scores from the first measured contrast, plus named input defects.
    with gzip.open(r/"input/model.tsv.gz","rt") as f:
        h=next(csv.reader(f,delimiter="\t"));ix=h.index((inp/"ligands.txt").read_text().splitlines()[0]);data=[(v[0],float(v[ix])) for v in csv.reader(f,delimiter="\t")]
    pos=set((inp/"geneset.txt").read_text().splitlines()); bg=set((inp/"background.txt").read_text().splitlines())
    positive=[g for g,v in data if g in pos and v>0][:8];negative=[g for g,v in data if g not in pos and v>0 and g in bg][:35]
    assert len(positive)>3 and len(negative)>10
    small=dict(data);l=h[ix];genes=positive+negative
    def put(name,items):p=di/name;p.write_text("\n".join(items)+"\n");return p
    model=put("panel.tsv",["target\t"+l]+[g+"\t"+str(small[g]) for g in genes])
    flat=put("constant.tsv",["target\t"+l]+[g+"\t0.2" for g in genes])
    alias=put("nonfinite.tsv",["target\t"+l]+[g+"\t"+("Inf" if i==2 else str(small[g])) for i,g in enumerate(genes)])
    gene=put("gene.txt",positive);back=put("bg.txt",genes);lig=put("lig.txt",[l])
    repeated=put("repeated.txt",positive+positive[:3]);repback=put("repbg.txt",genes+negative[:4])
    empty_target=put("no-top.txt",[min(genes,key=small.get)])
    inp0=dict(model=model,geneset=gene,background=back,ligands=lig,**{"r-library":PREFIX/"R-library"})
    lr=put("lr.tsv",["from\tto",l+"\tR1"]);wt=put("weighted.tsv",["from\tto\tweight",l+"\tR1\t0.75"])
    rec=put("receptor.txt",["R2"]);missing=put("unknown.txt",["__missing__"])
    dup=put("duplig.txt",[l,l])
    cases=[("missing-input",3,{"model":di/"gone"},"Restore --model"),("missing-rscript",3,{"rscript":di/"gone"},"--rscript"),
        ("missing-lib",3,{"r-library":di/"absent"},"--r-library"),("partial-edges",2,{"receptors":rec},"together"),
        ("unmatched-ligand",2,{"ligands":missing},"absent from the model"),("duplicate-ligand",2,{"ligands":dup},"duplicate candidate"),
        ("one-class",2,{"geneset":back},"one positive"),("nonfinite",2,{"model":alias},"nonfinite"),
        ("zero-targets",0,{"geneset":empty_target,"top-targets":1},"no qualifying target"),
        ("zero-receptors",0,{"receptors":rec,"lr-network":lr,"weighted-lr":wt},"No weighted receptor"),
        ("duplicated-response",0,{"geneset":repeated,"background":repback},"multiplicity"),("constant",0,{"model":flat},"constant")]
    rows=[]
    for name,code,scope,text in cases:
        dest=d/name
        if not dest.exists():
            proc=subprocess.run(command(jar,dict(inp0,**scope,out=dest)),capture_output=True,text=True)
            assert proc.returncode==code,(name,proc.returncode,proc.stderr[-420:])
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"]==code
        note=(dest/"WARNINGS.md").read_text();assert text.lower() in note.lower(),(name,note)
        assert (dest/"activities.tsv").exists()==(code==0)
        rows.append(dict(name=name,exit_code=code,diagnostic=text))
    t=d/"duplicated-response"
    with (t/"runtime.tsv").open() as f:stats=next(csv.DictReader(f,delimiter="\t"))
    assert int(stats["matched_positive"])==len(positive)+3 and int(stats["matched_negative"])==len(negative)+4
    # Independently confirm repeated rows have the original evaluation weight.
    script='a<-commandArgs(TRUE);.libPaths(c(a[1],.libPaths()));m<-read.delim(a[2],row.names=1,check.names=FALSE);x<-nichenetr::predict_ligand_activities(readLines(a[3]),readLines(a[4]),as.matrix(m),readLines(a[5]));stopifnot(identical(x,readRDS(a[6])$activities))'
    subprocess.run(["Rscript","--vanilla","-e",script,PREFIX/"R-library",model,repeated,repback,lig,t/"original.rds"],check=True)
    save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=digest(jar),cases=rows,duplicated_response_matches_original=True))
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
