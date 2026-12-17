"""R016 numerical comparison using the original VasoMetrics macro functions and ImageJ."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

MACRO_SHA="579d1513753f3c089424fdf563054f083208d413116778a88263aec1283efeef"
IMAGEJ_SHA="2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20"
REFERENCE=r"""
import ij.ImagePlus;
import ij.gui.*;
import ij.macro.Interpreter;
import ij.process.ShortProcessor;
import java.nio.file.*;
import java.io.*;
import java.awt.image.BufferedImage;
import java.util.*;
import javax.imageio.*;

public class Reference {
    static String range(int first,int last) {
        return String.join("\n",source.subList(first-1,last))+"\n";
    }
    static List<String> source;
    static String eval(String s) {
        String result=new Interpreter().run("setOption(\"ExpandableArrays\",true);\n"+s,"");
        if(result==null) throw new IllegalStateException("Macro execution failed");
        return result;
    }
    static String widths(String data,int length) {
        // Run original per-line normalization followed by the intact macro width functions.
        return eval("allValues=newArray("+data+"); profiles=newArray; n="+length+";\n"+
            "for (j=0; j<allValues.length; j+=n) {profile=Array.slice(allValues,j,j+n);\n"+
            range(261,264)+"}\n"+
            "fwhms=getFWHMFromProfiles(profiles,n,0.375);\n"+range(190,192)+
            "txt=d2s(mean,9)+\",\"+d2s(stdDev,9);\n"+
            "for(j=0;j<fwhms.length;j++) txt=txt+\",\"+d2s(fwhms[j],9);\n"+
            "return txt;\n"+range(269,305)+range(351,379));
    }
    static String through() {
        // Use the macro geometry directly, replacing the ROI display by endpoint capture.
        return eval("x=newArray(18,50,86); y=newArray(26,50,62); cLength=12; cSpace=8.5; txt=\"\";\n"+
            range(112,114)+range(131,163)+
            "txt+=d2s(maxOf(val[0],val[1]),9)+\",\"+d2s(inverseSlope*maxOf(val[0],val[1])+invYInt,9)+\",\"+"+
            "d2s(minOf(val[0],val[1]),9)+\",\"+d2s(inverseSlope*minOf(val[0],val[1])+invYInt,9)+\"\\n\";\n"+
            range(171,179)+"}\nreturn txt;\n"+range(233,240));
    }
    static void compare(String key,BufferedImage image,List<String> lines,PrintWriter out) {
        var imp=new ImagePlus("synthetic",new ShortProcessor(image));
        var values=new StringJoiner(",");
        int n=0;
        PlotWindow.interpolate=true;
        for (String line:lines) {
            double[] z=Arrays.stream(line.split(",")).mapToDouble(Double::parseDouble).toArray();
            imp.setRoi(new Line(z[0],z[1],z[2],z[3]));
            double[] profile=new ProfilePlot(imp,false).getProfile();
            n=profile.length;
            for(double v:profile) values.add(Double.toString(v));
        }
        out.println(key+","+widths(values.toString(),n));
    }
    public static void main(String[] args) throws Exception {
        source=Files.readAllLines(Path.of(args[0]));
        String coords=through();
        Files.writeString(Path.of("coordinates.csv"),coords);
        var lines=coords.lines().filter(s->!s.isBlank()).toList();
        var writer=ImageIO.getImageWritersByFormatName("TIFF").next();
        var projection=new BufferedImage(108,92,BufferedImage.TYPE_USHORT_GRAY);
        try(var out=new PrintWriter("original.csv");
            var stream=ImageIO.createImageOutputStream(new File("synthetic.tif"))) {
            writer.setOutput(stream);
            writer.prepareWriteSequence(null);
            for(int k=1;k<=3;k++) {
                var image=new BufferedImage(108,92,BufferedImage.TYPE_USHORT_GRAY);
                for(int y=0;y<92;y++) for(int x=0;x<108;x++) {
                    double mid=50+(k-2)*1.4+(x-50)*(x<50?.75:1.0/3.0);
                    double f=(y-mid)/((1.8+0.45*k)+Math.sin(x*.15)*.3);
                    int v=(int)Math.round(990+45000*Math.exp(-.5*f*f)+35*Math.cos(.4*y+.1*x));
                    image.getRaster().setSample(x,y,0,v);
                    projection.getRaster().setSample(x,y,0,Math.max(v,projection.getRaster().getSample(x,y,0)));
                }
                writer.writeToSequence(new IIOImage(image,null,null),null);
                compare("frame"+k,image,lines,out);
            }
            writer.endWriteSequence();
            writer.dispose();
            compare("max",projection,lines,out);
            for(String s:Files.readAllLines(Path.of("profiles.csv"))) {
                var parts=s.split(";",3);
                out.println(parts[0]+","+widths(parts[2],Integer.parseInt(parts[1])));
            }
        }
    }
}
"""

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def compare(args,folder):
    ijm=args.source/"VasoMetrics.ijm"
    imagej=args.source/"ij-1.54p.jar"
    if sha(ijm)!=MACRO_SHA or sha(imagej)!=IMAGEJ_SHA:
        raise ValueError("Supply the two pinned original reference files")
    profiles=[
        [0,1,4,8,4,1,0], [0]*7, [1,2,3,4,5,6,7],
        [0,4,0,0,4,0,0], [0,2,2,8,4,2,1], [0,1,3,4,1,0,100],
        [1,3,3,3,3,1,0], [0,1,0,1,1,0,0], [5,2,4,1,6,4,0],
        [7,5,1,3,2,7,0], [4,2,4,2,2,1,1], [9,7,3,1,8,5,6],
    ]
    records=["frame\tline\tsamples"]
    reference=[]
    for frame in range(1,4):
        vectors=profiles if frame==1 else [[14+frame*x for x in line] for line in profiles]
        data=[",".join(map(str,line)) for line in vectors]
        reference.append("raw"+str(frame)+";7;"+",".join(data))
        records.extend(f"{frame}\t{i+1}\t{x}" for i,x in enumerate(data))
    (folder/"profiles.csv").write_text("\n".join(reference)+"\n",encoding="utf8")
    (folder/"profiles.tsv").write_text("\n".join(records)+"\n",encoding="utf8")
    (folder/"path.tsv").write_text("x\ty\n18\t26\n50\t50\n86\t62\n",encoding="utf8")
    (folder/"Reference.java").write_text(REFERENCE,encoding="utf8")
    subprocess.run([args.java,"-Djava.awt.headless=true","-cp",imagej,"Reference.java",ijm],
                   cwd=folder,check=True,timeout=180)
    original={}
    for line in (folder/"original.csv").read_text().splitlines():
        key,*vals=line.split(",")
        original[key]=list(map(float,vals))
    assert original["max"][0]>max(original["frame"+str(i)][0] for i in range(1,4))
    def run(name,op,file,*flags,want=0):
        dest=folder/name
        call=[args.java,"-Djava.awt.headless=true","-jar",args.jar,"vasometrics",op,"--input",file,
              "--out",dest,"--pixel-width","0.375",*flags,"--no-log","--no-config"]
        proc=subprocess.run(call,cwd=folder,capture_output=True,timeout=120)
        if want!=proc.returncode:
            raise AssertionError((want,proc.returncode,proc.stderr[-500:]))
        if want:
            assert ("SKIP3" if want==3 else "FAIL2") in proc.stderr.decode(errors="replace")
            assert not (dest/"diameters.tsv").exists()
        return dest
    frames=run("series","image","synthetic.tif","--through","path.tsv","--length","24",
               "--spacing","3.1875","--stack","frames")
    projection=run("projected","image","synthetic.tif","--lines",frames/"crosslines.tsv","--stack","max")
    raw=run("raw","profiles","profiles.tsv")
    geom=read(frames/"crosslines.tsv")
    coords=(folder/"coordinates.csv").read_text().strip().splitlines()
    assert len(coords)==len(geom)==10
    for line,record in zip(coords,geom):
        for key,v in zip(("x1","y1","x2","y2"),map(float,line.split(","))):
            assert math.isclose(float(record[key]),v,rel_tol=0,abs_tol=1e-8),(record,key,v)
    total=undefined=0
    seen=set()
    for foldername,prefix in [(frames,"frame"),(projection,"max"),(raw,"raw")]:
        rows=read(foldername/"diameters.tsv")
        summaries=read(foldername/"frames.tsv")
        for summary in summaries:
            key=prefix+summary["frame"] if prefix!="max" else prefix
            seen.add(key)
            table=[r for r in rows if r["frame"]==summary["frame"]]
            actual=[float(summary["mean"]),float(summary["sd"])]+[float(r["raw_width"]) for r in table]
            assert len(actual)==len(original[key])
            for index,(x,y) in enumerate(zip(actual,original[key])):
                if math.isnan(y):
                    assert math.isnan(x),(key,index,x,y)
                    undefined+=1
                else:
                    assert math.isclose(x,y,rel_tol=0,abs_tol=1e-8),(key,index,x,y)
                if index>=2:
                    displayed=float(table[index-2]["diameter"])
                    if y==0 or math.isnan(y):
                        assert math.isnan(displayed)
                    else:
                        assert displayed==x
                total+=1
    assert len(seen)==len(original)==7
    run("missing","profiles","absent.tsv",want=3)
    (folder/"unequal.tsv").write_text("frame\tline\tsamples\n1\ta\t0,3,0,0\n1\tb\t0,5,4,1,0\n")
    run("unequal","profiles","unequal.tsv",want=2)
    return dict(cross_lines=len(geom),matched_coordinates=4*len(geom),matched_fields=total,
                matched_nan=undefined,frame_summaries=len(seen),raw_profiles=3*len(profiles),
                image_lines=4*len(geom),missing_input_exit=3,unequal_length_exit=2)

def main():
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("java","jar","source","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    args=parser.parse_args()
    for k,p in vars(args).items():
        setattr(args,k,p.absolute())
    with tempfile.TemporaryDirectory() as d:
        results=compare(args,Path(d))
    report=dict(jar_sha256=sha(args.jar),macro_sha256=MACRO_SHA,imagej_sha256=IMAGEJ_SHA,
                fixture="Synthetic 16-bit grayscale TIFF, three frames and a maximum projection",results=results)
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
    print(results)

if __name__=="__main__":
    main()
