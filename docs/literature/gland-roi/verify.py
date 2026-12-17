# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise R046 offline drawing, calibrated export, reimport and analytic rectangle controls."""
import argparse
from base64 import b64decode
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
from tempfile import TemporaryDirectory
import zlib


def require(test, detail):
    if not test:
        raise ValueError(detail)


def fixture():
    """Grayscale PNG, with no external assets."""
    def chunk(name, data):
        return struct.pack(">I", len(data))+name+data+struct.pack(">I", zlib.crc32(name+data))
    pixels = b"".join(bytes([0])+bytes((x+y)%192 for x in range(128)) for y in range(80))
    return (b"\x89PNG\r\n\x1a\n"+chunk(b"IHDR", struct.pack(">IIBBBBB",128,80,8,0,0,0,0))
            +chunk(b"IDAT", zlib.compress(pixels))+chunk(b"IEND", b""))


def box(left, top, right, bottom):
    return [[left,top],[right,top],[right,bottom],[left,bottom]]


RINGS = [
    ("G1","MUC6+","include",box(4,4,40,36)),
    ("G1","MUC6+","include",box(36,4,52,36)),
    ("G1","MUC6+","exclude",box(20,16,24,20)),
    ("G2","control","include",box(52,4,100,36)),
    ("G3","MUC6+","include",box(4,40,52,72)),
]

# Imaging units, means of CD3, CD4, CD8 and TCRdelta, measured bounds, expected decision and assigned gland.
CELLS = [
    (5, 26,21,10,10, box(8,8,16,16), "counted","G1"),
    (6, 26,20,11,10, box(56,24,66,34), "counted","G2"),
    (5, 26,20,10,11, box(20,16,24,20), "outside",""),
    (6, 26,20,10,10, box(48,8,56,16), "no_majority",""),
    (6, 26,20,10,11, box(49,20,57,28), "counted","G2"),
    (4.99,26,20,10,10, box(30,20,35,25), "below_diameter",""),
    (6, 25,21,11,11, box(10,45,20,55), "cd3_negative",""),
    (9, 26,21,11,11, box(16,12,28,24), "centroid_outside",""),
    (6, 26,20,10,10, box(110,8,120,18), "outside",""),
]

DRIVER = r"""
<script>
window.addEventListener('load',async()=>{
 try {
   const $=id=>document.getElementById(id), check=(ok,m)=>{if(!ok)throw Error(m)};
   const canvas=$('drawing'), click=id=>$(id).click();
   check($('photo').naturalWidth===128,'missing image');
   function point([x,y],kind='pointerdown') {
     const r=canvas.getBoundingClientRect();
     canvas.dispatchEvent(new PointerEvent(kind,{pointerId:8,button:0,
       clientX:r.left+r.width*x/128,clientY:r.top+r.height*y/80}));
   }
   point([1,1]);point([1,1],'pointerup');click('undo');
   $('zoom').value='2';$('zoom').dispatchEvent(new Event('input'));
   for(const [i,[id,group,role,points]] of DATA.entries()){
     $('gland').value=id;$('group').value=group;$('role').value=role;
     if(i===0){
       point(points[0]);for(const p of points.slice(1))point(p,'pointermove');point(points[3],'pointerup');
     } else {
       for(const p of points){point(p);point(p,'pointerup')}
     }
     click('finish');
   }
   check($('rings').children.length===5,'ring list');
   let blob,download;
   URL.createObjectURL=v=>{blob=v;return 'blob:test'};
   HTMLAnchorElement.prototype.click=function(){download=this.download};
   click('export');
   check(download==='outlines.tsv','export name');
   const text=await blob.text();
   document.body.setAttribute('data-result',btoa(text));
 } catch(e) {document.body.setAttribute('data-error',e.message)}
});
</script>
"""


def draw(browser, root, directory):
    html = (directory/"annotate.html").read_text(encoding="utf8")
    page = directory/"exercise.html"
    page.write_text(html.replace("</body>", DRIVER.replace("DATA",json.dumps(RINGS))+"</body>"),encoding="utf8")
    p = subprocess.run([browser,"--headless","--disable-gpu","--no-first-run","--no-default-browser-check",
                        "--disable-background-networking","--disable-sync","--user-data-dir="+str(root/"profile"),
                        "--window-size=1200,800","--virtual-time-budget=2000","--dump-dom",page.as_uri()],
                       cwd=root,capture_output=True,timeout=75,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    doc = p.stdout.decode("utf8",errors="replace")
    match = re.search('data-result="([^"]+)"', doc)
    error = re.search('data-error="([^"]+)"', doc)
    require(p.returncode==0 and match, error[1] if error else p.stderr[-720:])
    return b64decode(match[1]).decode("utf8")


def rows(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def run(args, root):
    image = root/"sample.png"
    image.write_bytes(fixture())
    digest = sha256(image.read_bytes()).hexdigest()

    def cli(op, out, *extra, expected=0, name="sample.png"):
        cmd=[args.java.resolve(),"-jar",args.jar.resolve(),"gland-roi",op,"--input",name,"--out",out,
             *extra,"--no-config","--no-log"]
        p=subprocess.run(cmd,cwd=root,capture_output=True,text=True,errors="replace",timeout=45)
        require(p.returncode==expected,f"{out} {p.returncode} {p.stdout} {p.stderr}")
        dest=root/out
        require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==expected,"exit code")
        if expected:
            label="FAIL2" if expected==2 else "SKIP3"
            require(label in p.stderr and label in (dest/"WARNINGS.md").read_text(),"warning "+out)
            require(not any((dest/s).exists() for s in ("glands.tsv","membership.tsv","section.png","annotate.html")),"partial "+out)
        return dest

    editor=cli("outline","editor","--spacing-um","0.5,2")
    text=draw(args.browser,root,editor)
    outlines=root/"outlines.tsv"
    outlines.write_text(text,encoding="utf8")
    parsed=rows(outlines)
    require(len(parsed)==20,"vertex count")
    for i,line in enumerate(parsed):
        g,group,role,points=RINGS[i//4]
        require(line["gland"]==g and line["group"]==group and line["role"]==role and line["image_sha256"]==digest,"binding")
        require((float(line["um_x"]),float(line["um_y"]))==(.5,2.),"spacing")
        require([float(line["x"]),float(line["y"])]==points[i%4],"coordinate "+str(line))
    replay=cli("outline","reimport","--outlines",outlines)
    require("const initial = [{" in (replay/"annotate.html").read_text(encoding="utf8"),"reimport")
    markers=["cell\tdiameter_um\tcd3\tcd4\tcd8\ttcrd"]
    vertices=["cell\tvertex\tx\ty"]
    for i,cell in enumerate(CELLS,1):
        markers.append("\t".join(map(str,[i,*cell[:5]])))
        vertices.extend(f"{i}\t{j}\t{x}\t{y}" for j,(x,y) in enumerate(cell[5],1))
    (root/"cells.tsv").write_text("\n".join(markers)+"\n")
    (root/"vertices.tsv").write_text("\n".join(vertices)+"\n")
    def count(tag, file, expected=0):
        return cli("count",tag,"--outlines",file,"--cells","cells.tsv","--vertices","vertices.tsv",expected=expected)
    out=count("measure",replay/"outlines.tsv")
    audit=rows(out/"membership.tsv")
    require([(r["decision"],r["assigned_gland"]) for r in audit]==[c[-2:] for c in CELLS],"cell calls")
    for r,overlap in zip(audit,[1,1,0,1/2,5/8,1,1,8/9,0]):
        require(math.isclose(float(r["fraction_inside"]),overlap,abs_tol=1e-12),"clipped cell area")
    controls={"G1":(1520,1),"G2":(1536,2),"G3":(1536,0),"MUC6+":(3056,1),"control":(1536,2)}
    phenotypes={"G1":{"CD3+CD4+CD8-TCRd-"},"G2":{"CD3+CD4-CD8+TCRd-","CD3+CD4-CD8-TCRd+"},"G3":set()}
    for key,file,n in [("gland","glands.tsv",27),("group","groups.tsv",18)]:
        values=rows(out/file)
        require(len(values)==n,"density table size")
        for r in values:
            name=r[key]
            area,calls=controls[name]
            if r["phenotype"]!="CD3+":
                target={"MUC6+":"G1","control":"G2"}.get(name,name)
                calls=int(r["phenotype"] in phenotypes[target])
            require(int(r["count"])==calls and float(r["area_um2"])==area and
                    math.isclose(float(r["cells_per_mm2"]),calls*1e6/area,rel_tol=1e-12),"density "+str(r))
    (root/"bad").write_text("invalid")
    cli("outline","missing","--spacing-um","1,1",expected=3,name="missing.png")
    cli("outline","invalid","--spacing-um","1,1",expected=2,name="bad")
    (root/"wrong.tsv").write_text(text.replace(digest,"f"*64))
    count("wrong","wrong.tsv",2)
    return {"jar_sha256":sha256(args.jar.read_bytes()).hexdigest(),"image_sha256":digest,
            "browser_exercise":"headless Chromium, pointer drag and click, zoom, undo, TSV Blob, reimport",
            "outlines":5,"calibrated_vertices":20,"glands":3,"cells":len(CELLS),"density_rows":45,
            "diagnostic_exit_codes":{"missing_image":3,"invalid_image":2,"wrong_image_binding":2},
            "group_area_um2_and_cd3_count":{"MUC6+":[3056,1],"control":[1536,2]}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","java","jar","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--browser",type=Path)
    args=parser.parse_args()
    if not args.browser:
        candidates=[shutil.which("chromium"),shutil.which("google-chrome"),shutil.which("msedge"),
                    Path(os.environ.get("ProgramFiles(x86)","C:/Program Files (x86)"))/"Microsoft/Edge/Application/msedge.exe"]
        args.browser=next((Path(p) for p in candidates if p and Path(p).is_file()),None)
    require(args.browser and args.browser.is_file(),"Supply --browser with a local headless Edge or Chromium executable")
    args.source.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=args.source.resolve(),prefix="gland controls ") as tmp:
        result=run(args,Path(tmp))
    with args.out.open("x",encoding="utf8",newline="\n") as output:
        json.dump(result,output,indent=2,sort_keys=True)
        output.write("\n")
