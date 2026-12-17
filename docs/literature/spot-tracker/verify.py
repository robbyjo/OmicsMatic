"""Compare R011 bead tracking with direct EPFL SpotTracker2D calls on synthetic movies."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

PLUGIN = "1180032df012937647d0162140fd4cde9548db1ec3a8aca658e79edc1a078ccf"
IJ = "2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20"

# Construct the reference on the in-memory image, before writing the TIFF.
REFERENCE = r"""
import ij.*;
import ij.io.FileSaver;
import ij.process.*;
import java.util.*;
import java.io.*;
import spottracker2d.*;
import additionaluserinterface.WalkBar;

class Direct {
    static void compare(String name, ImagePlus image, PointTrack anchor, boolean refine) throws Exception {
        Handler handler=new Handler(image,1);
        if (anchor==null) anchor=handler.findBestStartingPoint(handler.volSource);
        Vector<PointTrack> nodes=new Vector<>();
        nodes.add(anchor);
        var tool=new Tracker(handler.volSource,handler,new WalkBar("Direct",false,false,false));
        try (var output=new PrintWriter(name+".csv")) {
            output.println((anchor.t+1)+","+anchor.x+","+anchor.y);
            if (!tool.run(anchor,nodes,4,1,0.05,0.1,0,refine)) throw new Exception("tracking failed");
            for (int i=0;i<image.getStackSize();i++)
                output.println((i+1)+","+(double)handler.xspot[i]+","+(double)handler.yspot[i]);
        }
    }
    static double bell(double x,double y) { return Math.exp(-0.5*(x*x+y*y)); }
    public static void main(String[] args) throws Exception {
        int w=60,h=45;
        var byteMovie=new ImageStack(w,h);
        var shortMovie=new ImageStack(w,h);
        Random noise=new Random(304);
        for (int t=0;t<13;t++) {
            var a=new ByteProcessor(w,h);
            var b=new ShortProcessor(w,h);
            double cx=20.3+4.1*Math.cos(t*0.52),cy=18.1+2.3*Math.sin(t*0.52);
            for (int y=0;y<h;y++) for (int x=0;x<w;x++) {
                a.set(x,y,(int)(8+(182+t)*bell(x-11-2*t,y-12-t)+(230+t)*bell(x-49,y-31)));
                b.set(x,y,(int)(250+noise.nextInt(120)+(43000+1300*t)*bell(x-cx,y-cy)));
            }
            byteMovie.addSlice(a);
            shortMovie.addSlice(b);
        }
        var a=new ImagePlus("decoy",byteMovie);
        var b=new ImagePlus("noisy",shortMovie);
        compare("automatic",a,null,false);
        compare("moving",a,new PointTrack(17,15,0,3,193),false);
        compare("refined",a,new PointTrack(17,15,0,3,193),true);
        compare("oscillating",b,null,true);
        if (!new FileSaver(a).saveAsTiffStack("decoy.tif") || !new FileSaver(b).saveAsTiffStack("noisy.tif"))
            throw new IOException("movie export failed");
    }
}
"""


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(cmd, folder, expected=0):
    r = subprocess.run(cmd, cwd=folder, timeout=390, capture_output=True)
    if r.returncode != expected:
        raise RuntimeError((r.returncode, (r.stdout+r.stderr)[-1200:]))
    if expected:
        assert ("SKIP3" if expected==3 else "FAIL2") in r.stderr.decode(errors="replace")


def compare(args, folder):
    plugin=args.source/"SpotTracker2D_.jar"
    imagej=args.source/"ij-1.54p.jar"
    assert sha(plugin)==PLUGIN and sha(imagej)==IJ
    cp=str(plugin)+os.pathsep+str(imagej)
    (folder/"Direct.java").write_text(REFERENCE, encoding="utf8")
    run([args.java,"-Djava.awt.headless=true","-cp",cp,"--source","17","Direct.java"], folder)
    base=[args.java,"-jar",args.jar,"spot-tracker"]

    def packaged(name, cmd, expected=0):
        dest = folder/name
        run([*base,*cmd,"--out",dest,"--no-config","--no-log"], folder, expected)
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"]==expected
        if expected:
            assert not (dest/"displacement.tsv").exists() and not (dest/"track.tsv").exists()
        return dest

    def track(name, movie, seed, refine, runtime=plugin, expected=0):
        return packaged(name,["track","--input",folder/movie,"--plugin",runtime,"--imagej",imagej,
                              "--seed",seed,"--delta","4","--cost","1,0.05,0.1,0","--refine",refine,
                              "--pixel-um","0.25","--reference-frame","4"],expected)

    results={}
    cases=[
        ("automatic","decoy.tif","auto","no"),
        ("moving","decoy.tif","4,17,15","no"),
        ("refined","decoy.tif","4,17,15","yes"),
        ("oscillating","noisy.tif","auto","yes"),
    ]
    for name,movie,seed,refine in cases:
        d=track(name,movie,seed,refine)
        assert not (d/"runtime").exists()
        with (folder/(name+".csv")).open(newline="") as file:
            header,*values=csv.reader(file)
        anchor,=rows(d/"seed.tsv")
        assert header==[anchor[col] for col in ("frame","x","y")]
        coords=[(float(x),float(y)) for frame,x,y in values]
        assert len(coords)==13
        output=rows(d/"displacement.tsv")
        assert len(output)==len(coords)
        if name=="automatic": assert all(z==(49.,31.) for z in coords)
        if name in ("moving","refined"):
            offset=.5 if name=="refined" else 0
            assert coords==[(11+2*i+offset,12+i+offset) for i in range(13)]
        if name=="oscillating":
            for i,(x,y) in enumerate(coords):
                assert math.dist((x,y),(20.8+4.1*math.cos(i*.52),18.6+2.3*math.sin(i*.52)))<0.5
        for i, row in enumerate(output):
            x,y=coords[i]
            assert int(row["frame"])==i+1 and (float(row["x"]),float(row["y"]))==(x,y)
            assert row["units"]=="um"
            assert float(row["dx"])==(x-coords[3][0])*.25
            assert float(row["dy"])==(y-coords[3][1])*.25
            assert math.isclose(float(row["distance"]),math.dist(coords[i],coords[3])*.25, abs_tol=1e-12)
            if i:
                assert math.isclose(float(row["step"]),math.dist(coords[i],coords[i-1])*.25, abs_tol=1e-12)
            else:
                assert row["step"]=="NA"
        replay=packaged(name+"-replay",["displacement","--input",d/"track.tsv",
                                       "--reference-frame","4","--pixel-um","0.25"])
        assert rows(replay/"displacement.tsv")==output
        results[name]=dict(frames=len(coords), matched_coordinates=2*len(coords),
                           displacement_values=4*len(coords)-1, seed=header)
    track("missing","decoy.tif","auto","no",folder/"absent.jar",3)
    track("invalid","decoy.tif","16,1,2","no",plugin,2)
    return dict(cases=results,missing_runtime_exit=3,bad_seed_exit=2)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for this verifier")
    parser=argparse.ArgumentParser(description=__doc__)
    for field in ("source","jar","java","out"):
        parser.add_argument("--"+field,required=True,type=Path)
    args=parser.parse_args()
    for field,value in vars(args).items():
        setattr(args,field,value.resolve())
    with tempfile.TemporaryDirectory() as td:
        report=compare(args,Path(td))
    report.update(jar_sha256=sha(args.jar),plugin_sha256=PLUGIN,imagej_sha256=IJ)
    with args.out.open("x",encoding="utf8") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    main()
