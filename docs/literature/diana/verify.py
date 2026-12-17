"""Headless DiAna 1.54 original JAR map and source table comparison, synthetic geometry only."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

SOURCES = {
    "DiAna_1.54.jar": (
        "https://github.com/JeffGilles/DiAna/releases/download/v1.54/DiAna_1.54.jar",
        "252fedb3fbb7f624bfe814900f449b73ad338a58414c2dc107a268ff58b61ebd"),
    "ij-1.53s.jar": (
        "https://repo.maven.apache.org/maven2/net/imagej/ij/1.53s/ij-1.53s.jar",
        "80b294359b0bb00ad69aa16a74e90b47cede3b9fb7aaa4e747a312250bc233a4"),
    "mcib3d-core-4.0.93.jar": (
        "https://mcib3d.frama.io/3d-suite-imagej/uploads/mcib3d-core-4.0.93.jar",
        "f32c660f2915f9f9c79c1aa36f8aee5ac03819d7f4adedfb7bf6eac5c9356729"),
    "Measures.java": (
        "https://raw.githubusercontent.com/JeffGilles/DiAna/06e393ed6d752e16d01856a7e10b43a6ed099d96/src/main/java/DiAna/Measures.java",
        "b4c1fb284a59a514b2ecd07a027b3791bb22cea1151b9c14741a2795c3dbc097"),
}
ORACLE = r"""package DiAna;
import ij.measure.ResultsTable;
import mcib3d.geom.Objects3DPopulation;
import mcib3d.image3d.ImageShort;
import java.io.*;
import java.nio.file.*;
import java.awt.image.BufferedImage;
import javax.imageio.ImageIO;

public class Oracle {
    static final int W=23,H=17;
    static String name;
    static void record(ResultsTable t) {
        try (var writer=new PrintWriter(name+".tsv","UTF-8")) {
            for (int i=0;i<t.size();i++) {
                writer.print(t.getLabel(i));
                for (String col:new String[]{"OverlapVolume(pxl)","ColocFromAvolume","ColocFromBvolume",
                        "ColocFromABvolume","Dist CenterA-CenterB"})
                    writer.print("\t"+t.getValue(col,i));
                writer.println();
            }
        } catch (IOException ex) {throw new UncheckedIOException(ex);}
    }
    static ImageShort make(String id, boolean binary, int[][] rectangles) throws Exception {
        var plane=new BufferedImage(W,H,binary?BufferedImage.TYPE_BYTE_GRAY:BufferedImage.TYPE_USHORT_GRAY);
        var source=new ImageShort(id,W,H,1);
        for (var r:rectangles) {
            for (int y=r[1];y<r[3];y++) for (int x=r[0];x<r[2];x++) {
                int value=binary?255:r[4];
                plane.getRaster().setSample(x,y,0,value);
                source.setPixel(x,y,0,value);
            }
        }
        if (!ImageIO.write(plane,"TIFF",new File(name+"-"+id+".tif"))) throw new IOException();
        if (!binary) return source;
        var pop=new segment().segClassic(source.getImagePlus(),1,1,W*H,false,false);
        var labels=new ImageShort(id,W,H,1);
        pop.drawInImage(labels);
        return labels;
    }
    static void compare(String key,boolean binary,int[][] a,int[][] b) throws Exception {
        name=key;
        var x=make("a",binary,a);
        var y=make("b",binary,b);
        var ax=new Objects3DPopulation(x);
        var by=new Objects3DPopulation(y);
        var m=new Measures(x,y,ax,by);
        m.computeColoc(true,true,false,false,false,0);
        var overlap=m.getImageColoc();
        try (var writer=new PrintWriter(name+".map","UTF-8")) {
            for (int h=0;h<H;h++) for (int w=0;w<W;w++)
                writer.println((int)x.getPixel(w,h,0)+"\t"+(int)y.getPixel(w,h,0)+"\t"+(int)overlap.getPixel(w,h,0));
        }
    }
    public static void main(String[] args) throws Exception {
        if (args.length==2) {
            var data=Files.readAllLines(Path.of(args[0]));
            var tiff=ImageIO.read(new File(args[1]));
            if (tiff.getWidth()!=W || tiff.getHeight()!=H || data.size()!=W*H) throw new AssertionError();
            for (int i=0;i<data.size();i++) {
                int label=Integer.parseInt(data.get(i).split("\t")[2]);
                if (tiff.getRaster().getSample(i%W,i/W,0)!=(label==0?0:255)) throw new AssertionError(i);
            }
            return;
        }
        int[][] a={{1,1,6,6,13},{6,6,8,8,13},{11,2,18,7,321},{0,12,3,15,2}};
        int[][] b={{3,0,5,4,17},{4,5,16,9,88},{12,1,17,4,991},{19,9,22,11,8}};
        compare("labels",false,a,b);
        compare("binary",true,a,b);
        compare("separate",false,new int[][]{{0,1,3,3,8}},new int[][]{{3,1,6,3,7}});
        name="extra";
        make("gate",false,new int[][]{{4,2,14,7,1}});
        make("normalizer",false,new int[][]{{2,0,14,8,1}});
    }
}
"""


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd, cwd, code=0):
    p = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=90)
    if p.returncode != code:
        raise RuntimeError(p.stdout + p.stderr)
    return p


def oracle(a, tmp):
    for name, (url, checksum) in SOURCES.items():
        if sha(a.source/name) != checksum:
            raise ValueError("Restore original bytes from "+url)
    jars = [str(a.source/k) for k in SOURCES if k.endswith(".jar")]
    cp = os.pathsep.join(jars)
    classes = tmp/"classes"
    classes.mkdir()
    driver = tmp/"Oracle.java"
    driver.write_text(ORACLE, encoding="utf-8")
    source = (a.source/"Measures.java").read_text(encoding="utf-8")
    # ResultsTable.show returns without publishing its table in a headless VM.
    # Change only this final display call for the second run.
    display = 'rtColoc.show("ColocResults");'
    if source.count(display) != 1:
        raise ValueError("Unexpected table output")
    capture = tmp/"Measures.java"
    capture.write_text(source.replace(display, "Oracle.record(rtColoc);"), encoding="utf-8")
    run([a.javac,"-proc:none","-encoding","UTF-8","-cp",cp,"-d",classes,capture,driver], tmp)
    original = tmp/"original"
    original.mkdir()
    run([a.java,"-Djava.awt.headless=true","-cp",cp+os.pathsep+str(classes),"DiAna.Oracle"],original)
    run([a.java,"-Djava.awt.headless=true","-cp",str(classes)+os.pathsep+cp,"DiAna.Oracle"],tmp)
    return cp+os.pathsep+str(classes)


def compare(a, tmp):
    cp = oracle(a,tmp)

    def invoke(dest, cmd, code=0):
        p = run([a.java,"-Djava.awt.headless=true","-jar",a.jar,"diana",*cmd,"--out",dest,"--no-config","--no-log"],tmp,code)
        if code:
            warning = "SKIP3" if code == 3 else "FAIL2"
            if warning not in p.stderr or warning not in (dest/"WARNINGS.md").read_text():
                raise ValueError("Required diagnostic missing")
            if list(dest.glob("*.tsv")) or list(dest.glob("*.tif")):
                raise ValueError("Failed runs must have no measurement files")

    def records(path):
        with path.open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    def check(x, y):
        if not math.isclose(float(x),float(y),rel_tol=0,abs_tol=1e-12):
            raise ValueError(f"{x} differs from {y}")
        return abs(float(x)-float(y))

    cases = []
    for name in ("labels", "binary", "separate"):
        original = tmp/"original"/(name+".map")
        pixels = original.read_text().splitlines()
        if pixels != (tmp/(name+".map")).read_text().splitlines():
            raise ValueError("Original plugin and source produced different map values")
        mode = "binary" if name == "binary" else "labels"
        dest = tmp/name
        cmd = ["area","--a",name+"-a.tif","--b",name+"-b.tif","--mode",mode,
               "--gate","extra-gate.tif","--normalizer","extra-normalizer.tif","--pixel-size-um","0.25"]
        invoke(dest, cmd)
        run([a.java,"-Djava.awt.headless=true","-cp",cp,"DiAna.Oracle",original,dest/"overlap.tif"],tmp)

        pairs = {(int(r["label_a"]),int(r["label_b"])):r for r in records(dest/"pairs.tsv")}
        errors = [0.0]
        for line in (tmp/(name+".tsv")).read_text().splitlines():
            ids, count, from_a, from_b, union, distance = line.split("\t")
            key = tuple(int(v) for v in re.fullmatch(r"objA(\d+)_objB(\d+)",ids).groups())
            row = pairs.pop(key)
            for col, value in (("overlap_pixels",count),("percent_a",from_a),("percent_b",from_b),
                               ("percent_union",union),("center_distance",0.25*float(distance)),
                               ("overlap_area",0.0625*float(count))):
                errors.append(check(row[col],value))
        if pairs:
            raise ValueError("Unexpected object pairs")

        masks = [tuple(map(int,r.split("\t"))) for r in pixels]
        objects = records(dest/"objects.tsv")
        expected_objects = []
        for column, channel in enumerate(["A", "B"]):
            for label in sorted({r[column] for r in masks if r[column]}):
                hits = [r[1-column] for r in masks if r[column] == label]
                expected_objects.append((channel, label, len(hits), sum(x > 0 for x in hits), len(set(hits)-{0})))
        if len(objects) != len(expected_objects):
            raise ValueError("Object count differs")
        for row, (channel, label, count, shared, partners) in zip(objects, expected_objects):
            if row["channel"] != channel:
                raise ValueError("Incorrect object order")
            for field, value in [("label",label),("pixels",count),("area",0.0625*count),
                                 ("overlap_pixels",shared),("partners",partners)]:
                check(row[field],value)
        areas = records(dest/"areas.tsv")
        if [r["selection"] for r in areas] != ["all","gate_positive","gate_negative"]:
            raise ValueError("Unexpected area breakdown")
        for j, row in enumerate(areas):
            chosen = [r for i,r in enumerate(masks)
                      if j == 0 or (4 <= i%23 < 14 and 2 <= i//23 < 7) == (j == 1)]
            na,nb,both = [sum(x>0 for x in col) for col in zip(*chosen)]
            for key,n in (("a",na),("b",nb),("overlap",both),("a_only",na-both),("b_only",nb-both)):
                check(row[key+"_pixels"],n)
                check(row[key+"_area"],0.0625*n)
            check(row["overlap_ratio"],both/96)
        cases.append({"fixture":name,"overlap_pixels":int(areas[0]["overlap_pixels"]),
                      "pairs":len(records(dest/"pairs.tsv")), "max_absolute_error":max(errors),
                      "objects":len(objects), "original_map_match":True, "area_breakdown_match":True})
    invoke(tmp/"missing",["area","--mode","labels","--a","missing.tif","--b","labels-b.tif"],3)
    invoke(tmp/"bad",["area","--mode","binary","--a","labels-a.tif","--b","labels-b.tif"],2)
    return {"jar_sha256":sha(a.jar), "verifier_sha256":sha(Path(__file__)),
            "source_sha256":{url:checksum for url,checksum in SOURCES.values()},
            "versions":{"DiAna":"1.54","ImageJ":"1.53s","mcib3d-core":"4.0.93"},
            "data":"synthetic rectangles, 23 by 17 pixels", "cases":cases,
            "missing_input_exit":3,"invalid_binary_exit":2}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", required=True)
    parser.add_argument("--javac")
    for name in ["jar","out","source"]:
        parser.add_argument("--"+name,type=Path,required=True)
    args = parser.parse_args()
    args.java = str(Path(shutil.which(args.java) or args.java).resolve(strict=True))
    args.javac = args.javac or str(Path(args.java).with_name("javac.exe" if os.name=="nt" else "javac"))
    args.jar = args.jar.resolve(strict=True)
    args.source = args.source.resolve(strict=True)
    with tempfile.TemporaryDirectory() as directory:
        report = compare(args,Path(directory))
    args.out.write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
