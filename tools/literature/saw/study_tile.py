"""Count the observed molecules in the registered adrenal image tile with original SAW CellBin."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import duckdb


def run(a):
    with a.jar.open("rb") as stream:
        assert hashlib.file_digest(stream,"sha256").hexdigest()==a.sha256
    a.out.mkdir(mode=0o700,exist_ok=False)
    crop=json.loads(a.crop.read_text())
    x,y,w,h=(crop[k] for k in ("x_start","y_start","width","height"))
    with gzip.open(a.gem,"rt") as stream:
        skip=0
        for line in stream:
            if not line.startswith("#"):
                assert line.rstrip()=="geneID\tx\ty\tMIDCount\tExonCount";break
            skip+=1
    con=duckdb.connect()
    records=con.execute(f"""select geneID,x-{x} as x,y-{y} as y,MIDCount,ExonCount
        from read_csv(?,delim='\t',skip={skip},header=true,
             columns={{'geneID':'VARCHAR','x':'INTEGER','y':'INTEGER','MIDCount':'INTEGER','ExonCount':'INTEGER'}})
        where x>=? and x<? and y>=? and y<?""",[str(a.gem),x,x+w,y,y+h]).fetchdf()
    assert len(records)>0
    input_gem=a.out/"tile.gem.gz";raw=a.out/"tile.raw.gef"
    with gzip.open(input_gem,"xt",compresslevel=1) as dest:
        dest.write("#FileFormat=GEMv0.1\n#BinType=Bin\n#BinSize=1\n#OffsetX=0\n#OffsetY=0\n")
        records.to_csv(dest,sep="\t",index=False)
    initial=dict(source=a.gem.name,crop=crop,rows=len(records),umi=int(records.MIDCount.sum()),
                 exon=int(records.ExonCount.sum()),genes=int(records.geneID.nunique()))
    guest=a.runtime/"bin/exec";direct=a.out/"direct.cellbin.gef"
    corrected=a.out/"direct-corrected";corrected.mkdir()

    def call(name,args):
        with (a.out/(name+".log")).open("x") as log:
            result=subprocess.run([str(x) for x in args],stdout=log,stderr=log,cwd=a.out)
        return result.returncode
    assert call("direct-bin",[guest,"cellCut","bgef","-i",input_gem,"-o",raw,"-O","Transcriptomics","-b","1","-t","4"])==0
    assert call("direct-cells",[guest,"cellCut","cgef","-i",raw,"-m",a.mask,"-o",direct])==0
    adj=call("direct-adjust",[guest,"cellCorrect","-i",raw,"-m",a.mask,"-d","10","-o",corrected])
    base=["java","-XX:ActiveProcessorCount=4","-Xmx2g","-jar",a.jar,"saw","cells-original","--input",raw,
          "--cell-mask",a.mask,"--threads","4","--runtime-dir",a.runtime]
    code=call("packaged-adjust",[*base,"--out",a.out/"packaged-adjusted"])
    initial.update(jar_sha256=a.sha256,direct_adjust_exit=adj,packaged_adjust_exit=code)
    if adj==0:
        assert code==0
    else:
        assert code!=0
        assert call("packaged-cells",[*base,"--adjust","false","--out",a.out/"packaged-unadjusted"])==0
    matrices={"unadjusted":direct}
    if adj==0:
        matrices["adjusted"],=corrected.glob("*.adjusted.cellbin.gef")
    for label,gef in matrices.items():
        assert call("native-summary-"+label,["java","-XX:ActiveProcessorCount=3","-Xmx2g","-jar",a.jar,
                    "saw","cell-summary","--gef",gef,"--export-matrix","true","--out",a.out/("native-"+label)])==0
    (a.out/"runs.json").write_text(json.dumps(initial,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for opt in ("jar","gem","crop","mask","runtime","out"):
        ap.add_argument("--"+opt,type=Path,required=True)
    ap.add_argument("--sha256",required=True)
    run(ap.parse_args())
