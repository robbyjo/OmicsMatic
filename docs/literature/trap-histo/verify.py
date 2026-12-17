# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent ImageJ and geometric checks on calibrated synthetic bone sections."""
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
import zlib

PINS = {
    "r016.xml":"c5b5ce9755bc7fe6180954942c461ddc6aa4ad9ec33394b999ee2d98b89bd34c",
    "article.pdf":"eac3e6f5da65d4e20b619f182160f73755f6f8456369582101ed11ee08372ac7",
    "ij-1.54p.jar":"2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20",
}
REFERENCE = r"""import ij.process.*;
import ij.plugin.filter.ParticleAnalyzer;
import ij.measure.*;
import ij.ImagePlus;
import java.awt.image.BufferedImage;
import java.nio.file.*;
import javax.imageio.ImageIO;

class Oracle {
    static final int W=160,H=210;
    static ByteProcessor blank() { return new ByteProcessor(W,H); }
    static void equal(String path,ByteProcessor ref) throws Exception {
        BufferedImage img=ImageIO.read(Path.of(path).toFile());
        for (int y=0;y<H;y++) for (int x=0;x<W;x++)
            if ((img.getRGB(x,y)&255)!=ref.get(x,y))
                throw new AssertionError(path+" mismatch at "+x+","+y+" ImageJ="+ref.get(x,y));
    }
    static void closing(ByteProcessor b) {
        b.dilate(1,0);
        b.erode(1,0);
    }
    public static void main(String[] args) throws Exception {
        ColorProcessor cp=new ColorProcessor(ImageIO.read(Path.of("section.png").toFile()));
        float[] h=new float[W*H],s=h.clone(),v=h.clone();
        cp.getHSB(h,s,v);
        ByteProcessor blue=blank(),red=blank(),roi=blank();
        for (int y=53;y<203;y++) for (int x=5;x<155;x++) {
            int i=y*W+x;
            roi.set(x,y,255);
            if (h[i]*360>=180 && h[i]*360<=260 && s[i]>=.2 && v[i]>=.1) blue.set(x,y,255);
            if ((h[i]*360<=25 || h[i]*360>=325) && s[i]>=.35 && v[i]>=.1) red.set(x,y,255);
        }
        equal("raw/roi.png",roi);
        equal("raw/bone.png",blue);
        equal("raw/osteoclasts.png",red);
        closing(blue);
        closing(red);
        equal("closed/bone.png",blue);
        equal("closed/osteoclasts.png",red);
        red.setThreshold(255,255,ImageProcessor.NO_LUT_UPDATE);
        ResultsTable rt=new ResultsTable();
        ParticleAnalyzer pa=new ParticleAnalyzer(ParticleAnalyzer.SHOW_NONE,Measurements.AREA,rt,1,Double.POSITIVE_INFINITY);
        if (!pa.analyze(new ImagePlus("closed",red))) throw new AssertionError("ParticleAnalyzer failed");
        double area=0;
        for (int i=0;i<rt.size();i++) area+=rt.getValue("Area",i);
        System.out.println("PARTICLES "+rt.size()+" "+area);
    }
}"""


def check(ok,why):
    if not ok:
        raise ValueError(why)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def chunk(key,data):
    return struct.pack(">I",len(data))+key+data+struct.pack(">I",zlib.crc32(key+data))


def section(path):
    w,h = 160,210
    pixels = [[b"\xff\xff\xff"]*w for _ in range(h)]
    def box(x,y,width,height,rgb):
        for row in pixels[y:y+height]:
            row[x:x+width] = [bytes.fromhex(rgb)]*width
    box(35,85,80,70,"0033EE")
    box(80,90,1,51,"FFFFFF")      # internal crack
    box(60,90,1,50,"90A0D0")      # weak blue connected to a strong seed
    box(45,80,7,5,"DD0022")
    box(53,80,6,5,"DD1122")
    box(115,102,7,10,"DD0011")
    box(75,156,5,4,"EE0011")      # one unlabelled row separates this fragment
    box(105,84,2,1,"FF0000")      # too small for the final profile
    box(8,8,30,15,"0000FF")       # outside R016 field
    box(8,23,30,10,"FF0000")
    data = b"".join(b"\0"+b"".join(row) for row in pixels)
    path.write_bytes(b"\x89PNG\r\n\x1a\n"+chunk(b"IHDR",struct.pack(">IIBBBBB",w,h,8,2,0,0,0))+
                     chunk(b"IDAT",zlib.compress(data))+chunk(b"IEND",b""))


def table(file):
    with file.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def verify(a,d):
    for file,pin in PINS.items():
        check(sha(a.source/file)==pin,"Restore pinned reference "+file)
    text = " ".join("".join(ET.parse(a.source/"r016.xml").getroot().itertext()).split())
    check("750 × 750 µm area 250 µm distal" in text and "TrapHisto" in text,"Study field")
    section(d/"section.png")
    def measure(dest,opts,rc=0):
        cmd = [a.java,"-jar",a.jar,"trap-histo","measure","--image","section.png",
               "--um-per-pixel","5","--r016","5,3","--out",dest,*opts]
        p = subprocess.run(cmd,cwd=d,capture_output=True,timeout=90)
        check(p.returncode==rc,(rc,p.returncode,p.stderr[-800:]))
        out = d/dest
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"]==rc,"Bad status")
        if rc:
            label = "FAIL2" if rc==2 else "SKIP3"
            check(label in p.stderr.decode(errors="replace") and label in (out/"WARNINGS.md").read_text(),label)
            check(not list(out.glob("*.tsv")) and not list(out.glob("*.png")),"Partial products")
            return None
        check("overlay.png" in (out/"WARNINGS.md").read_text(),"Missing supervision notice")
        result, = table(out/"measurements.tsv")
        return {k:float(v) for k,v in result.items()}

    raw = measure("raw",["--gap-px","1"])
    closed = measure("closed",["--gap-px","1","--close-bone","1","--merge","1"])
    (d/"Oracle.java").write_text(REFERENCE,encoding="utf8")
    check_ij = subprocess.run([a.java,"-Djava.awt.headless=true","--class-path",a.source/"ij-1.54p.jar",
                               "Oracle.java"],cwd=d,capture_output=True,timeout=90)
    check(check_ij.returncode==0,check_ij.stderr[-1600:])
    check(b"PARTICLES 4 162.0" in check_ij.stdout,check_ij.stdout)
    check(raw["OcN"]==5 and raw["bone_px"]==5549 and raw["oc_px"]==157,"Unclosed field")
    check(closed["OcN"]==4 and closed["oc_px"]==162,"ImageJ component count and total area")
    analyzed = measure("measured",["--gap-px","1","--fill-holes","1","--bone-seed","70",
                                   "--erode-bone","1","--merge","1","--min-pixels","5"])
    # Rectangle: perimeter 2(80+70), OC contact spans 14,10,5 plus a one-pixel halo at both ends.
    expected = dict(roi_px=22500,bone_px=5600,oc_px=160,BS_faces=300,OcS_faces=35,OcN=3,
                    tissue_mm2=.5625,bone_mm2=.14,bone_pct=100*5600/22500,BS_mm=1.5,
                    OcS_mm=.175,OcN_per_BS_mm=2,OcS_per_BS_pct=100*35/300,
                    OcN_per_bone_mm2=3/.14,OcN_per_tissue_mm2=3/.5625)
    for k,x in expected.items():
        check(math.isclose(analyzed[k],x,rel_tol=1e-12),(k,x,analyzed[k]))
    objects = table(d/"measured/objects.tsv")
    check([int(r["pixels"]) for r in objects]==[70,70,20],"Individual component areas")
    masks = ["--bone-mask","measured/bone.png","--trap-mask","measured/osteoclasts.png"]
    check(analyzed==measure("replay",masks+["--gap-px","1"]),"Reviewed mask replay")
    touching = measure("touching",masks)
    check(touching["OcN"]==2 and touching["OcS_faces"]==24,"Direct contact only")
    measure("missing",["--bone-mask","absent.png","--trap-mask","absent.png"],3)
    measure("bad",["--bone","1,2,100,3,0,100"],2)
    measure("conflict",["--bone-mask","measured/bone.png","--trap-mask","measured/bone.png"],2)
    return dict(jar_sha256=sha(a.jar),source_sha256=PINS,synthetic_only=True,original_traphisto_executed=False,
                matched_imagej_masks=5,compared_pixels=160*210*5,imagej_closed_components=4,
                measured=analyzed,exact_contact=touching,mask_replay=True,
                diagnostics={"missing":3,"invalid":2,"overlap":2})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","jar","java","out"):
        parser.add_argument("--"+key,type=lambda s: Path(s).absolute(),required=True)
    args=parser.parse_args()
    check(not args.out.exists(),"Choose a new output file")
    with TemporaryDirectory(dir=args.source,prefix="verify-trap-") as directory:
        result=verify(args,Path(directory))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(result,f,sort_keys=True,indent=2)
        f.write("\n")
    print("PASS: ImageJ masks and particles, calibrated geometry, reviewed-mask replay and diagnostics")
