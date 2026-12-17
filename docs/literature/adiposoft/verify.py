"""Compare packaged automatic and reviewed-label measurements with Adiposoft 1.16."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import zipfile

ADIPOSOFT="1de6c6880bd49908e8a26f4ef72cc098f45fb743a4188bbe2e38c8f33bdcaff7"
IMAGEJ="76c0dffa3bea0b1c9d78bbba73f127717428b981d1d69523a25bc9b119a81034"
# Abstract disks with varying diameters and contacts at the boundaries.
DRAW = """
setBatchMode(true);
run("Colors...", "foreground=black background=white selection=yellow");
newImage("Test", "8-bit black", 512, 384, 1);
setForegroundColor(120,120,120);
run("Select All");
run("Fill");
setForegroundColor(237,237,237);
for (row=0;row<6;row++){
  for (col=0;col<8;col++){
    n=32+(row+col)%5*6;
    makeOval(col*64+1,row*64+3,n,n);
    run("Fill");
  }
}
run("Select None");
setForegroundColor(0,0,0);
"""
EXPORT = """
for(i=0;i<nResults;i++) {
 print("EXPECTED "+d2s(getResult("Area",i),9)+" "+d2s(getResult("D-eq",i),9));
}
roiManager("save","original.zip");
newImage("labels","8-bit black",512,384,1);
for(i=0;i<nResults;i++) {
 roiManager("select",i);
 setForegroundColor(i+1,i+1,i+1);
 run("Fill");
}
run("Select None");
saveAs("Tiff","labels.tif");
"""

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def contents(path):
    with zipfile.ZipFile(path) as z:
        return {n:z.read(n) for n in z.namelist()}

def compare(args,work,case):
    edges,scale,low,high=case
    units="pixel" if scale==1 else "um"
    plugin=args.source/"adip.jar"
    ij=args.source/"1.51j.jar"
    with zipfile.ZipFile(plugin) as jar:
        lines=jar.read("Adiposoft.ijm").decode("utf8").splitlines()
    def extract(first,last):
        return "\n".join(lines[first-1:last])+"\n"
    # Keep the original segmentation, automatic size filter, ROI collection and D-eq loop.
    # Replace interactive initialization and final display with fixture input and export.
    body=DRAW
    if edges=="exclude":
        body+='run("RGB Color");\n'
    body+='saveAs("Tiff","test.tif"); close(); open("test.tif"); MyTitle=getTitle();\n'
    body+=f'r={scale}; d={low}; D={high}; exedges={str(edges=="exclude").lower()};\n'
    body+=extract(332,414)+extract(437,442)+EXPORT
    script=work/"reference.ijm"
    script.write_text(body,encoding="utf8")
    command=[args.java,"-XX:ActiveProcessorCount=1","-Duser.home="+str(work),"-Djava.io.tmpdir="+str(work),"-Dplugins.dir="+str(work),
             "-cp",ij,"ij.ImageJ","-batch",script]
    proc=subprocess.run(command,cwd=work,capture_output=True,check=True,timeout=120)
    expected=[tuple(map(float,line.split()[1:])) for line in proc.stdout.decode(errors="replace").splitlines()
              if line.startswith("EXPECTED ")]
    assert len(expected)>=5 and len(expected)==len(contents(work/"original.zip"))
    header="replicate\tsection\timage\tfile\tpixel_size\n"
    for mode,filename in [("segment","test.tif"),("labels","labels.tif")]:
        catalog=work/(mode+".tsv")
        catalog.write_text(header+f"R\tS\tA\t{filename}\t{scale}\n",encoding="utf8")
        result=work/mode
        opts=["--plugin",plugin,"--imagej",ij,"--min-diameter",str(low),"--max-diameter",str(high),
              "--edges",edges] if mode=="segment" else []
        cmd=[args.java,"-jar",args.jar,"adiposoft",mode,"--units",units,"--images",catalog,
             "--out",result,*opts,"--no-config","--no-log"]
        subprocess.run(cmd,cwd=work,check=True,timeout=390)
        objects=read(result/"objects.tsv")
        assert len(expected)==len(objects)
        for number,(row,(a,d)) in enumerate(zip(objects,expected),1):
            assert int(row["object"])==number
            assert float(row["area"])==a and abs(float(row["D-eq"])-d)<1e-8
        image,=read(result/"images.tsv")
        section,=read(result/"sections.tsv")
        assert int(image["count"])==int(section["count"])==len(expected)
        for index,key in enumerate(["area","D-eq"]):
            mean=math.fsum(x[index] for x in expected)/len(expected)
            for observed in [image["mean_"+key],section["pooled_mean_"+key],section["image_mean_"+key]]:
                assert abs(float(observed)-mean)<1e-8
        if mode=="segment":
            assert contents(result/image["roi_zip"])==contents(work/"original.zip")
    for filename,code in [("missing.tif",3),("reference.ijm",2)]:
        catalog.write_text(header+f"R\tS\tA\t{filename}\t1\n",encoding="utf8")
        rejected=work/("error"+str(code))
        p=subprocess.run([args.java,"-jar",args.jar,"adiposoft","labels","--units","pixel",
                          "--images",catalog,"--out",rejected,"--no-config","--no-log"],
                         capture_output=True,cwd=work,timeout=60)
        assert p.returncode==code and not (rejected/"objects.tsv").exists()
        assert (b"FAIL2" if code==2 else b"SKIP3") in p.stderr
    return dict(objects=len(expected),matching_rois=len(expected),matching_area_diameter_pairs=2*len(expected),
                units=units,pixel_size=scale,diameter_bounds=[low,high])

def main():
    if not __debug__:
        raise ValueError("Enable comparison assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","source","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    args=parser.parse_args()
    for k,v in vars(args).items():
        setattr(args,k,v.resolve())
    assert sha(args.source/"adip.jar")==ADIPOSOFT and sha(args.source/"1.51j.jar")==IMAGEJ
    records={}
    for case in [("keep",0.5,5,75),("exclude",1,35,64)]:
        with tempfile.TemporaryDirectory() as d:
            records[case[0]]=compare(args,Path(d),case)
    report=dict(jar_sha256=sha(args.jar),plugin_sha256=ADIPOSOFT,imagej_sha256=IMAGEJ,
                results=records,missing_exit=3,invalid_exit=2)
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")

if __name__=="__main__":
    main()
