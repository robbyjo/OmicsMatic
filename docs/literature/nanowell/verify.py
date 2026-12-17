# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare offline nanowell measurements with pinned ImageJ and known synthetic occupancy."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import zipfile
import zlib

PINS = {
    "r007.xml":"9b77bc1a6b4e9f8e6dd6ef411fb4cfd48c22d6854b4864a324b86c417263f220",
    "up/SmartChipApp.xlsx":"eb35534c7f6bdab3a0ef2e23cfd468bb6366965ba082c5ad7967ad5965ffe99a",
    "up/README.md":"0c614b505b7dfba6c87f578b6020dcd91bf827eac8189f95c7ef2504e45ca619",
    "ij-1.54p.jar":"2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20",
}
REFERENCE = r"""import ij.*;
import ij.measure.*;
import ij.plugin.filter.ParticleAnalyzer;
import ij.process.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

class Oracle {
    public static void main(String[] args) throws Exception {
        try (var out=Files.newBufferedWriter(Path.of("expected.tsv"))) {
            out.write("well_id\tchannel\tarea_px\tx\ty\twidth\theight\tcentroid_x\tcentroid_y\tmean\tpeak\n");
            for (String channel:List.of("green","red")) {
                ImageProcessor image=IJ.openImage(channel+".png").getProcessor();
                if (image.getBitDepth()!=16) throw new IOException("Expected 16-bit PNG");
                for (String line:Files.readAllLines(Path.of("thresholds.tsv"))) {
                    String[] cols=line.split("\t");
                    int threshold=Integer.parseInt(cols[channel.equals("green")?3:4]);
                    if (threshold<0) continue;
                    int x=Integer.parseInt(cols[1]),y=Integer.parseInt(cols[2]);
                    image.setRoi(x,y,96,80);
                    ImageProcessor tile=image.crop();
                    tile.setThreshold(threshold,65535,ImageProcessor.NO_LUT_UPDATE);
                    ResultsTable table=new ResultsTable();
                    int flags=Measurements.AREA|Measurements.RECT|Measurements.CENTROID|Measurements.MIN_MAX|Measurements.MEAN;
                    var pa=new ParticleAnalyzer(ParticleAnalyzer.SHOW_NONE,flags,table,150,Double.POSITIVE_INFINITY);
                    if (!pa.analyze(new ImagePlus("tile",tile))) throw new IOException("Particle analysis failed");
                    for (int i=0;i<table.size();i++) {
                        // ImageJ centroids refer to pixel centers, the CLI reports pixel indices.
                        out.write(cols[0]+"\t"+channel+"\t"+table.getValue("Area",i)
                                  +"\t"+(x+table.getValue("BX",i))+"\t"+(y+table.getValue("BY",i))
                                  +"\t"+table.getValue("Width",i)+"\t"+table.getValue("Height",i)
                                  +"\t"+(x+table.getValue("X",i)-0.5)+"\t"+(y+table.getValue("Y",i)-0.5)
                                  +"\t"+table.getValue("Mean",i)+"\t"+table.getValue("Max",i)+"\n");
                    }
                }
            }
        }
    }
}"""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(ok,why):
    if not ok:
        raise ValueError(why)


def source(root):
    for name,pin in PINS.items():
        check(sha(root/name)==pin,"Restore the pinned file "+name)
    paper = " ".join(ET.parse(root/"r007.xml").getroot().itertext())
    check("SmartChipApp" in paper and "Singly occupied wells" in paper,"R007 method")
    with zipfile.ZipFile(root/"up/SmartChipApp.xlsx") as book:
        strings = ["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
        fields = {}
        # Only the image-analysis parameters, no workbook formulas or macros.
        for node in sheet.findall(".//{*}c"):
            addr = node.get("r")
            if addr and addr[0] in "AB" and addr[1:].isdigit() and 32<=int(addr[1:])<=42:
                v = node.findtext("{*}v")
                fields[addr] = strings[int(v)] if node.get("t")=="s" else float(v)
        parameters = {fields["A"+str(i)]:fields["B"+str(i)] for i in range(32,43)}
    check(list(parameters.values())==[20,150,1500,1024,128,1.5,.6,48,50,24,50],"Unexpected template")
    return parameters


def png(file,rows):
    def chunk(key,data):
        return struct.pack(">I",len(data))+key+data+struct.pack(">I",zlib.crc32(key+data))
    w,h=len(rows[0]),len(rows)
    raw=b"".join(b"\0"+struct.pack(">"+str(w)+"H",*row) for row in rows)
    file.write_bytes(b"\x89PNG\r\n\x1a\n"+chunk(b"IHDR",struct.pack(">IIBBBBB",w,h,16,0,0,0,0))+
                     chunk(b"IDAT",zlib.compress(raw))+chunk(b"IEND",b""))


def fixture(root,p):
    green = [[1000]*384 for _ in range(240)]
    red = [[300]*384 for _ in range(240)]
    def spot(i,plane,x=10,y=10,w=16,h=16,level=None):
        if level is None:
            level = 5000 if plane is green else 900
        x += (i%4)*96
        y += (i//4)*80
        for line in plane[y:y+h]:
            line[x:x+w]=[level]*w
    spot(1,green)
    spot(2,red)
    spot(3,green)
    spot(3,red,x=12)
    spot(4,green)
    spot(4,green,x=56)
    spot(5,green)
    spot(5,red,x=52)
    spot(6,green,w=40,h=40)
    spot(7,green,level=2023)
    spot(8,red,w=10,h=10)
    spot(9,green,x=0)
    spot(10,green)
    spot(10,green,x=28)
    for x in [8,36,64]:
        spot(11,green,x=x,level=2024)
    png(root/"green.png",green)
    png(root/"red.png",red)
    def threshold(plane,i,x,y):
        values = [v for row in plane[y:y+80] for v in row[x:x+96]]
        low=min(values)
        delta=max(values)-low
        if delta<p["Minimum Intensity Range Ch"+str(i)]:
            return -1
        return low+math.ceil(max(p[f"Minimum Channel {i} Difference"],delta*p[f"Threshold Percent Ch{i}"]/100))
    cuts = {}
    with (root/"wells.tsv").open("w") as f,(root/"thresholds.tsv").open("w") as ref:
        print("well_id\tx\ty\twidth\theight",file=f)
        for i in range(12):
            key = f"w{i:02}"
            x,y=(i%4)*96,(i//4)*80
            print(key,x,y,96,80,sep="\t",file=f)
            cuts[key]=(threshold(green,1,x,y),threshold(red,2,x,y))
            print(key,x,y,*cuts[key],sep="\t",file=ref)
    return cuts


def read(file):
    with file.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def verify(a,root):
    params = source(a.source)
    cuts = fixture(root,params)
    (root/"Oracle.java").write_text(REFERENCE,encoding="utf8")
    ref = subprocess.run([a.java,"-Djava.awt.headless=true","--class-path",a.source/"ij-1.54p.jar",
                          "Oracle.java"],cwd=root,capture_output=True,timeout=90)
    check(ref.returncode==0,ref.stderr[-1300:])
    def run(dest,opts=(),rc=0):
        out = root/dest
        result = subprocess.run([a.java,"-jar",a.jar,"nanowell","measure","--green","green.png",
                                 "--red","red.png","--wells","wells.tsv","--out",dest,*opts],
                                cwd=root,capture_output=True,timeout=90)
        check(result.returncode==rc,(result.returncode,rc,result.stderr[-900:]))
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"]==rc,"Status")
        if rc:
            label="SKIP3" if rc==3 else "FAIL2"
            check(label in result.stderr.decode(errors="replace") and label in (out/"WARNINGS.md").read_text(),label)
            check(not list(out.glob("*.tsv")) and not (out/"overlay.png").exists(),"Partial results")
        else:
            check("overlay.png" in (out/"WARNINGS.md").read_text(),"No supervision warning")
            check((out/"overlay.png").read_bytes().startswith(b"\x89PNG"),"Overlay")
        return out

    out = run("auto")
    expect=read(root/"expected.tsv")
    actual=read(out/"objects.tsv")
    def order(r):
        return r["well_id"],r["channel"],float(r["y"]),float(r["x"])
    check(len(expect)==len(actual)==15,("Wrong number of components",len(expect),len(actual)))
    for ref,row in zip(sorted(expect,key=order),sorted(actual,key=order)):
        check(order(ref)==order(row),"Component mapping")
        for k,v in ref.items():
            if k not in ("well_id","channel"):
                check(math.isclose(float(v),float(row[k]),abs_tol=1e-8),(row["well_id"],k,v,row[k]))
    wells = read(out/"wells.tsv")
    truth = [("empty","none"),("single","live"),("single","dead"),("single","dead"),
             ("doublet","live"),("doublet","mixed"),("unresolved","unresolved"),("empty","none"),
             ("empty","none"),("unresolved","unresolved"),("unresolved","unresolved"),("multiplet","live")]
    check([(r["occupancy"],r["state"]) for r in wells]==truth,"Well labels")
    for row in wells:
        thresholds = [row["green_threshold"],row["red_threshold"]]
        check(thresholds==["NA" if k<0 else str(k) for k in cuts[row["well_id"]]],"Template threshold")
    check(wells[8]["below_area"]=="1" and "dual_positive" in wells[3]["flags"],"Review flags")
    (root/"review.tsv").write_text("well_id\tlive\tdead\tother\nw06\t2\t0\t0\nw09\t0\t1\t0\n")
    review = run("reviewed",["--review","review.tsv"])
    revised = read(review/"wells.tsv")
    check([r["auto_occupancy"] for r in revised]==[r["occupancy"] for r in wells],"Automatic calls lost")
    check(revised[6]["occupancy"]=="doublet" and revised[9]["state"]=="dead","Manual corrections")
    check(sha(out/"objects.tsv")==sha(review/"objects.tsv"),"Review changed underlying objects")
    absolute = run("absolute",["--profile","absolute","--green-threshold","2023","--red-threshold","900"])
    check(read(absolute/"wells.tsv")[7]["state"]=="live","Absolute threshold")
    run("missing",["--review","absent.tsv"],3)
    run("invalid",["--min-extent","2"],2)
    (root/"wells.tsv").write_text("well_id\tx\ty\twidth\theight\na\t1\t1\t8\t8\nb\t3\t3\t5\t5\n")
    run("overlap",rc=2)
    return dict(jar_sha256=sha(a.jar),source_sha256=PINS,workbook=params,imagej_objects=len(actual),
                synthetic_wells=len(wells),matched_cutoffs=24,reviews=2,profiles=["template","absolute"],
                wells_sha256=sha(out/"wells.tsv"),objects_sha256=sha(out/"objects.tsv"),
                study_images=False,smartchipapp_executed=False,diagnostics={"missing":3,"invalid":2,"overlap":2})


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("source","java","jar","out"):
        ap.add_argument("--"+name,type=lambda s: Path(s).absolute(),required=True)
    args=ap.parse_args()
    check(not args.out.exists(),"Choose a fresh output")
    with TemporaryDirectory(dir=args.source,prefix="verify-well-") as directory:
        result=verify(args,Path(directory))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print("PASS: workbook parameters, ImageJ components, synthetic states, review and diagnostics")
