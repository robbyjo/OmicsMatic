"""Exercise invalid/missing inputs, valid warning cases and literal NumPy-state replay on real mouse data."""
import csv
import gzip
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from original_references import sha,save
from original_qualify import args,table

def main(d,jar):
    tag=sha(jar)[:12];out=d/("diagnostics-"+tag);out.mkdir()
    f=d/"tutorial";base=("upstream",30,"small","predict");records={}
    def command(label,overrides,exitcode,expected,required_log=False,base_case=base):
        dest=out/label;cmd=args(d,jar,base_case,dest)
        for k,val in overrides.items():
            flag="--"+k
            if flag in cmd:
                i=cmd.index(flag)
                if val is None:del cmd[i:i+2]
                else:cmd[i+1]=str(val)
            elif val is not None:cmd.extend([flag,str(val)])
        proc=subprocess.run(cmd,capture_output=True,text=True)
        (out/(label+".log")).write_text(proc.stdout+proc.stderr)
        assert proc.returncode==exitcode,(label,proc.returncode,proc.stdout,proc.stderr)
        notice=dest/"WARNINGS.md";msg=notice.read_text() if notice.exists() else ""
        assert expected.lower() in msg.lower(),(label,msg)
        if required_log:assert (dest/"caller.log").stat().st_size>0
        assert (dest/"predictions.tsv").exists()==(exitcode==0)
        records[label]=dict(exit_code=exitcode,required_notice=expected,caller_log_present=(dest/"caller.log").is_file())
        return dest

    def source_matrix(name,file,change):
        with gzip.open(file,"rt") as f1:rows=list(csv.reader(f1,delimiter="\t"))
        with (out/name).open("w") as f2:csv.writer(f2,delimiter="\t",lineterminator="\n").writerows(change(rows))
        return out/name
    command("missing-matrix",{"reference":out/"missing.tsv"},3,"--reference")
    command("missing-python",{"python":out/"missing-python"},3,"--python")
    command("wrong-revision",{"source":Path.home()/".local/opt/omicsmatic/spage/p009"},3,"Restore the three original",True)
    command("too-few-neighbors",{"reference":source_matrix("49.tsv",f/"small-reference.tsv.gz",lambda a:a[:50])},2,"at least 50",True)
    command("constant-real-Flt1",{"reference":f/"pilot-sparse-reference.tsv.gz"},2,"constant",True)
    command("too-many-pvs",{"n-pv":1000},2,"exceeds",True)
    command("duplicate-cell",{"spatial":source_matrix("dup.tsv",f/"small-spatial.tsv.gz",lambda a:[*a,a[1]])},2,"unique nonempty cell",True)
    command("novel-held-out",{"mode":"leave-one-out"},2,"both matrices",True)
    shared=out/"target.txt";shared.write_text("Lamp5\n")
    leaking=command("shared-predict",{"genes":shared},0,"also used to align")
    assert "principal-vector angle" in (leaking/"WARNINGS.md").read_text()
    def flatten(a):
        col=a[0].index("Lamp5")
        for row in a[1:]:row[col]="0"
        return a
    c=command("undefined-correlation",{"genes":shared,"mode":"leave-one-out","spatial":source_matrix("flat.tsv",f/"small-spatial.tsv.gz",flatten)},0,"Spearman correlation was undefined")
    assert table(c/"metrics.tsv")[0]["spearman"]=="NA"
    # Symmetric spatial cells leave the middle cell at the exact mean;
    # cosine distance to a zero vector is one, which the original excludes.
    symmetric=out/"numeric-spatial.tsv";symmetric.write_text("cell_id\tA\tB\nc1\t3\t2\nc2\t1\t2\nc3\t2\t3\nc4\t2\t1\ncenter\t2\t2\n")
    circle=out/"numeric-ref.tsv"
    with circle.open("w") as f1:
        w=csv.writer(f1,delimiter="\t",lineterminator="\n");w.writerow(["cell_id","A","B","C"])
        for i in range(64):
            a=2*math.pi*i/64;w.writerow(["ref"+str(i),2+math.cos(a),2+math.sin(a),1+i/64])
    part=command("numeric-mixed-support",{"spatial":symmetric,"reference":circle,"n-pv":2,"genes":None},0,"undefined original neighbor support")
    audit={r["cell_id"]:r for r in table(part/"diagnostics.tsv")}
    assert audit["center"]["status"]=="no-neighbors" and all(audit["c"+str(i)]["status"]=="supported" for i in range(1,5))
    assert table(part/"predictions.tsv")[-1]["C"]=="NA" and float(table(part/"original-predictions.tsv")[-1]["C"])==0
    records["numeric-mixed-support"].update(supported_cells=4,unsupported_cells=1,literal_source_value=0,reported_value="NA")
    state_file=out/"rng.json";real_output=out/"direct-rng.tsv"
    prefix=Path.home()/".local/opt/omicsmatic/spage"
    code="""from pathlib import Path
import json,sys,numpy as np,pandas as pd
from SpaGE.main import SpaGE
folder,state_file,pred_file=map(Path,sys.argv[1:]);random=np.random.RandomState(19);random.normal(size=37);state=random.get_state()
assert state[3]==1
state_file.write_text(json.dumps(dict(bit_generator=state[0],keys=state[1].tolist(),pos=state[2],has_gauss=state[3],cached_gaussian=state[4])))
sp=pd.read_csv(folder/'spatial.tsv.gz',sep='\\t',index_col=0);ref=pd.read_csv(folder/'reference.tsv.gz',sep='\\t',index_col=0)
pred={}
for gene in (folder/'held.txt').read_text().split():
    np.random.set_state(state);pred[gene]=SpaGE(sp.drop(columns=[gene]),ref,15,[gene])[gene].to_numpy()
pd.DataFrame(pred,index=sp.index).to_csv(pred_file,sep='\\t',index_label='cell_id')
"""
    env=dict(os.environ,PYTHONPATH=str(prefix/"p009"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    with (out/"direct-rng.log").open("w") as log:
        subprocess.run([prefix/"runtime/bin/python","-c",code,f,state_file,real_output],env=env,check=True,stdout=log,stderr=subprocess.STDOUT)
    actual=command("advanced-numpy-state",{"seed":None,"rng-state":state_file},0,"",base_case=("p009",15,"full","leave-one-out"))
    x=table(real_output);y=table(actual/"predictions.tsv");assert len(x)==len(y)==3405
    delta=0.;n=0
    default=table(d/"direct/p009-15-full-leave-one-out/predictions.tsv");changed=0.
    for aa,bb,cc in zip(x,y,default):
        assert aa["cell_id"]==bb["cell_id"]==cc["cell_id"]
        for gene in (f/"held.txt").read_text().split():
            delta=max(delta,abs(float(aa[gene])-float(bb[gene])));changed=max(changed,abs(float(aa[gene])-float(cc[gene])));n+=1
    assert delta<1e-11 and changed>1e-4
    assert sha(state_file) in (actual/"manifest.yaml").read_text()
    records["advanced-numpy-state"].update(checked_values=n,max_difference=delta,max_difference_from_zero_seed=changed,has_cached_gaussian=True)
    command("both-seed-and-state",{"rng-state":state_file},2,"Choose one")
    bad=out/"bad-state.json";j=json.loads(state_file.read_text());j["keys"][0]=-1;save(bad,j)
    command("invalid-state",{"seed":None,"rng-state":bad},2,"624 unsigned",True)
    save(d/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),profiles=records))
if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]))
