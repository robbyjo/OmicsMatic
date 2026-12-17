"""Verify OpenComet 1.3.1 ROI measurements and both summaries on a synthetic headless fixture."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import tempfile
import zipfile


ARCHIVE = "bfa3d01a00222ddce5d286fa2b53e322a7b4b2e9827c876098d0631edb95e81f"
PLUGIN = "84118dbef77bc95085ba616bce93806e954cd319cb98a3620dcca6a8143cd439"
IMAGEJ = "76c0dffa3bea0b1c9d78bbba73f127717428b981d1d69523a25bc9b119a81034"

# The synthetic shapes have zero background outside each ROI. Export each actual ImageJ
# mask independently. No original measurement values are used to build the profile input.
DRIVER = r"""
import ij.ImagePlus;
import ij.process.*;
import ij.gui.*;
import java.awt.image.BufferedImage;
import javax.imageio.ImageIO;
import java.io.*;
import java.util.*;
import java.awt.Rectangle;
public class Original {
    private static boolean member(Roi r,ImageProcessor mask,int x,int y) {
        Rectangle b=r.getBounds();
        return b.contains(x,y) && mask.getPixel(x-b.x,y-b.y)!=0;
    }
    public static void main(String[] args) throws Exception {
        ij.Prefs.blackBackground=true;
        ByteProcessor image=new ByteProcessor(320,620);
        for (int i=0;i<6;i++) {
            int length=i==5 ? 188 : 104+2*i;
            int radius=23;
            for (int y=-radius;y<=radius;y++) for (int x=-radius;x<=length+radius;x++) {
                int dx=x<0 ? x : Math.max(0,x-length);
                if (dx*dx+y*y<=radius*radius) {
                    int value=(int)(75+5*i+95*Math.exp(-(x*x+y*y)/(180.+24*i)));
                    image.putPixel(61+x,57+98*i+y,value);
                }
            }
        }
        ImagePlus fixture=new ImagePlus("synthetic",image);
        ImageIO.setUseCache(false);
        BufferedImage signal=new BufferedImage(320,620,BufferedImage.TYPE_BYTE_GRAY);
        BufferedImage[] planes=new BufferedImage[3];
        for(int k=0;k<3;k++) planes[k]=new BufferedImage(320,620,BufferedImage.TYPE_BYTE_GRAY);
        for(int x=0;x<320;x++) for(int y=0;y<620;y++) signal.getRaster().setSample(x,y,0,image.getPixel(x,y));
        ImageIO.write(signal,"png",new File("signal.png"));
        Comet[] items=new CometAnalyzer().cometAnalyzerRun(fixture,CometAnalyzer.HEADFIND_AUTO);
        if (items==null || items.length!=6) throw new AssertionError("Unexpected ROI count");
        int normal=0,outlier=0;
        try (PrintWriter p=new PrintWriter("input.tsv"); PrintWriter m=new PrintWriter("measure.tsv")) {
            p.println("object\tstatus\tregion\tx\tpixels\tintensity_sum");
            for (Comet c:items) {
                if(c.status==Comet.VALID) normal++;
                else if(c.status==Comet.OUTLIER) outlier++;
                else throw new AssertionError("Unexpected status");
                m.println(c.getMeasurementString("\t")+"\t"+c.headCentroid+"\t"+c.tailCentroid);
                Roi roi=c.cometRoi,head=c.headRoi,tail=new ShapeRoi(roi).not(new ShapeRoi(head));
                Roi[] masks={roi,head,tail};
                String[] names={"comet","head","tail"};
                for(int k=0;k<masks.length;k++){
                    Rectangle b=masks[k].getBounds();
                    ImageProcessor mask=masks[k].getMask();
                    for(int x=b.x;x<b.x+b.width;x++){
                        int count=0,sum=0;
                        for(int y=b.y;y<b.y+b.height;y++){
                            if(member(masks[k],mask,x,y)){
                                count++;
                                sum+=image.getPixel(x,y);
                                planes[k].getRaster().setSample(x,y,0,c.id);
                            }
                        }
                        p.println(c.id+"\t"+(c.status==Comet.VALID?"normal":"outlier")+
                                "\t"+names[k]+"\t"+x+"\t"+count+"\t"+sum);
                    }
                }
            }
        }
        if(normal!=5 || outlier!=1) throw new AssertionError("Expected five normal and one outlier");
        for(int k=0;k<3;k++) ImageIO.write(planes[k],"png",new File("mask"+k+".png"));
        var all=new HashMap<ImagePlus,Comet[]>();
        all.put(fixture,items);
        try (PrintWriter sum=new PrintWriter("summary.tsv")) {
            sum.print(new CometStatistics(all,Comet.VALID).getStatisticsString("\t","normal"));
            sum.print(new CometStatistics(all,Comet.VALID|Comet.OUTLIER).getStatisticsString("\t","normal+outlier"));
        }
    }
}
"""


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def compare(a, p):
    if digest(a.source) != ARCHIVE or digest(a.imagej) != IMAGEJ:
        raise ValueError("Check the official source ZIP and ImageJ 1.51j JAR against opencomet.md")
    with zipfile.ZipFile(a.source) as z:
        plugin = z.read("OpenComet_.jar")
    if hashlib.sha256(plugin).hexdigest() != PLUGIN:
        raise ValueError("Unexpected plugin JAR")
    (p / "plugin.jar").write_bytes(plugin)
    (p / "Original.java").write_text(DRIVER, encoding="ascii")
    java = [a.java, "-Djava.awt.headless=true", "-Duser.home="+str(p)]
    subprocess.run([*java, "-cp", "plugin.jar"+os.pathsep+str(a.imagej), "Original.java"],
                   cwd=p, check=True, timeout=120, stdout=subprocess.DEVNULL)
    subprocess.run([*java, "-jar", a.jar, "opencomet", "measure", "--input", "input.tsv",
                    "--out", "native", "--no-config", "--no-log"], cwd=p, check=True, timeout=120)
    reference = rows(p / "measure.tsv")
    outliers = ",".join(r[0] for r in reference if r[1] == "outlier")
    subprocess.run([*java, "-jar", a.jar, "opencomet", "masks", "--image", "signal.png",
                    "--comet", "mask0.png", "--head", "mask1.png", "--tail", "mask2.png",
                    "--outliers", outliers, "--out", "masks", "--no-config", "--no-log"],
                   cwd=p, check=True, timeout=120)
    for name in ("measurements.tsv", "summary.tsv"):
        if (p / "native" / name).read_bytes() != (p / "masks" / name).read_bytes():
            raise ValueError("PNG and profile outputs differ for "+name)
    header, *native = rows(p / "native/measurements.tsv")
    if len(reference) != 6 or len(header) != 20:
        raise ValueError("Unexpected dimensions")
    for expected, actual in zip(reference, native, strict=True):
        if expected[:2] != actual[:2] or list(map(float, expected[2:])) != list(map(float, actual[2:])):
            raise ValueError(("measurements", expected, actual))
    summary = rows(p / "summary.tsv")
    labels, *data = rows(p / "native/summary.tsv")
    by_group = {(r[0], r[1]): dict(zip(labels, r, strict=True)) for r in data}
    if len(by_group) != 32 or len(summary) != 10:
        raise ValueError("Unexpected summary dimensions")
    for row in summary:
        stat = "plugin_median" if row[0] == "Median" else row[0].lower()
        for j, metric in enumerate(header[2:18]):
            actual = by_group[row[2], metric]
            if float(row[j+3]) != float(actual[stat]):
                raise ValueError((row[2], metric, stat, row[j+3], actual[stat]))
            if stat == "plugin_median":
                values = [float(r[j+2]) for r in reference if row[2] == "normal+outlier" or r[1] == "normal"]
                if len(values) != int(actual["n"]) or statistics.median(values) != float(actual["conventional_median"]):
                    raise ValueError("Incorrect conventional median or group size")
    if "1.5 times" not in (p / "native/WARNINGS.md").read_text(encoding="utf-8"):
        raise ValueError("Missing median warning")
    return {"jar_sha256": digest(a.jar), "source_sha256": ARCHIVE, "plugin_sha256": PLUGIN,
            "imagej_sha256": IMAGEJ, "versions": {"opencomet": "1.3.1", "imagej": "1.51j"},
            "results": {"normal": 5, "outlier": 1, "png_equivalent": True,
                        "matched_measurements": 96, "matched_centroids": 12,
                        "matched_summary_values": 160, "conventional_medians": 32,
                        "olive_moments": [float(r[17]) for r in reference]},
            "data": "synthetic intensity profiles and plugin masks"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("jar", "source", "imagej", "out"):
        parser.add_argument("--"+option, type=Path, required=True)
    args = parser.parse_args()
    args.jar = args.jar.resolve(strict=True)
    args.imagej = args.imagej.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="opencomet-") as work:
        record = compare(args, Path(work))
    with args.out.open("x", encoding="utf-8", newline="\n") as result:
        json.dump(record, result, indent=2, sort_keys=True, allow_nan=False)
        result.write("\n")
