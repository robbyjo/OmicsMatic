"""Compare native coordinates and SVG geometry to pinned R on the two Ensembl 116 mammalian gene trees."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_table(path, rows):
    with path.open("w", newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def prepare(src, symbol, folder):
    data=json.loads((src/f"{symbol}.mammals.json").read_text())
    taxa=[["label","species","event"]]
    expr=[["label","terminal_branch","parent_branch"]]
    species=set()
    def visit(node, parent=None):
        branch=node["branch_length"]
        if node.get("children"):
            text="("+",".join(visit(c,node) for c in node["children"])+")"
            if "bootstrap" in node.get("confidence",{}):
                text+=str(node["confidence"]["bootstrap"])
        else:
            text=node["id"]["accession"]
            taxon=node["taxonomy"]["scientific_name"]
            species.add(taxon)
            taxa.append([text,taxon,parent["events"]["type"]])
            expr.append([text,branch,parent["branch_length"]])
        return text+":"+str(branch)
    (folder/"tree.nwk").write_text(visit(data["tree"])+";\n")
    write_table(folder/"metadata.tsv",taxa);write_table(folder/"heatmap.tsv",expr)
    return {"source_ensembl_tree":data["id"],"tips":len(taxa)-1,"species":len(species),"gene_names_include_paralogs":True}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def execute(cmd,log):
    with log.open("wb") as f:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT,check=True)


def comparisons(n,d):
    source=read(d/"nodes.tsv"); actual=read(n/"nodes.tsv")
    assert len(source)==len(actual)
    errors=[]
    def equal(a,b):
        e=abs(float(a)-float(b))
        assert math.isfinite(e) and e<1e-10,(a,b)
        errors.append(e)
    for a,b in zip(actual,source,strict=True):
        for col in ("parent","node","label","isTip","species","event"):
            assert a[col]==b[col],(col,a,b)
        for col in ("x","y","branch","angle","branch.length"):
            if col in b and b[col]!="NA":equal(a[col],b[col])
    seg=read(n/"segments.tsv")
    assert len(seg)==2*len(actual)
    for i,name in enumerate(("horizontal","vertical"),start=1):
        rows=read(d/f"segments-{i}.tsv")
        ss=[s for s in seg if s["layer"]==name]
        for a,b in zip(ss,rows,strict=True):
            assert (a["node"],a["parent"])==(b["node"],b["parent"])
            for col in ("x","y","xend","yend"):equal(a[col],b[col])
    heat=read(n/"heatmap.tsv"); src=read(d/"heatmap.tsv")
    for a,b in zip(heat,src,strict=True):
        assert (a["label"],a["variable"])==(b["lab"],b["variable"])
        if a["value"]!="NA" and b["value"]!="NA":
            try:equal(a["value"],b["value"])
            except ValueError:assert a["value"]==b["value"]
        else:assert a["value"]==b["value"]
        for col in ("x","y","width","height"):equal(a[col],b[col])
        assert a["fill"]==("none" if b["fill"]=="NA" else b["fill"]),(a,b)
    svg=ET.parse(n/"figure.svg").getroot(); ns="{http://www.w3.org/2000/svg}"
    view=list(map(float,svg.attrib["viewBox"].split()))
    paths=svg.findall(ns+"line");rect=[r for r in svg.findall(ns+"rect") if r.get("class")=="tile"]
    markers=svg.findall(ns+"circle")
    text=[x for x in svg.findall(ns+"text") if x.get("class")=="tip-label"]
    points=read(d/"points.tsv")
    assert len(paths)==len(seg) and len(rect)==len(heat) and len(markers)==len(points)
    sx=[];sy=[]
    for e,s in zip(paths,seg,strict=True):
        assert e.get("class")==s["layer"] and e.get("data-node")==s["node"]
        for k,z,collector in [("x","x1",sx),("xend","x2",sx),("y","y1",sy),("yend","y2",sy)]:
            collector.append((float(s[k]),float(e.get(z))))
    def axis(items):
        a=min(items);b=max(items);m=(b[1]-a[1])/(b[0]-a[0]);c=a[1]-a[0]*m
        for x,y in items:equal(m*x+c,y)
        return m,c
    mx,cx=axis(sx);my,cy=axis(sy); assert mx>0 and my<0
    for r,s in zip(rect,heat,strict=True):
        x,y,w,h=(float(s[k]) for k in ("x","y","width","height"))
        assert r.get("fill")==s["fill"] and r.get("data-label")==s["label"] and r.get("data-variable")==s["variable"]
        for k,v in [("x",mx*(x-w/2)+cx),("y",my*(y+h/2)+cy),("width",mx*w),("height",-my*h)]:equal(r.get(k),v)
    # ggplot's point layer groups categories; native SVG retains ape ID order. Distinct tip y values
    # keep these symbols disjoint. Compare each original mark with its exact node identity.
    points_by_node={z["node"]:z for z in points}
    assert set(points_by_node)=={m.get("data-node") for m in markers}
    for m in markers:
        p=points_by_node[m.get("data-node")]
        assert m.get("data-node")==p["node"] and m.get("fill")==({"grey50":"#7F7F7F"}.get(p["colour"],p["colour"])),(m.attrib,p)
        equal(m.get("cx"),mx*float(p["x"])+cx);equal(m.get("cy"),my*float(p["y"])+cy)
    expected=[a["species"] for a in actual if a["isTip"]=="TRUE" and a["species"] not in ("NA","")]
    assert [t.text for t in text]==expected
    for t in text:
        assert 0<=float(t.get("x"))<view[2] and 0<=float(t.get("y"))<view[3]
    guides={g.get("data-scale"):g for g in svg.findall(ns+"g") if g.get("class")=="legend"}
    assert set(guides)=={"Tip colour · event","Heatmap value"}
    legend_rows=0
    by_node={a["node"]:a for a in actual}
    reference_event={}
    for p in points:
        v=by_node[p["node"]]["event"]
        reference_event["Missing" if v=="NA" else v]={"grey50":"#7F7F7F"}.get(p["colour"],p["colour"])
    def swatches(group):
        return {r.get("data-value"):r.get("fill") for r in group.findall(ns+"rect") if r.get("class")=="legend-swatch"}
    assert swatches(guides["Tip colour · event"])==reference_event
    legend_rows+=len(reference_event)
    values={}
    for t in src: values[t["value"]]="none" if t["fill"]=="NA" else t["fill"]
    hg=guides["Heatmap value"]
    ramp=[r for r in hg.findall(ns+"rect") if r.get("class")=="legend-ramp"]
    if ramp:
        bounds=[t for t in hg.findall(ns+"text") if t.get("class") in {"legend-minimum","legend-maximum"}]
        nums=[(float(k),v) for k,v in values.items() if k!="NA"]
        assert [float(t.text) for t in bounds]==[min(nums)[0],max(nums)[0]]
        assert ramp[0].get("fill")==min(nums)[1] and ramp[-1].get("fill")==max(nums)[1]
        legend_rows+=2
    else:
        assert swatches(hg)=={("Missing" if k=="NA" else k):v for k,v in values.items()}
        legend_rows+=len(values)
    for g in guides.values():
        for t in g.findall(ns+"text"):
            assert 0 < float(t.get("x")) < view[2] and 0 < float(t.get("y")) < view[3]
    return {"nodes":len(actual),"source_legend_endpoints_and_categories":legend_rows,
            "all_legend_values_and_original_rgb_match":True,"source_segment_rows":len(seg),"source_point_colours":len(points),
            "heatmap_tiles":len(heat),"missing_tiles":sum(t["value"]=="NA" for t in heat),"all_source_fills_equal":True,
            "source_tip_labels":len(text),"svg_branch_lines":len(paths),"svg_tiles":len(rect),
            "all_svg_endpoints_and_tile_bounds_match_source_affine_projection":True,
            "all_svg_text_anchors_inside_canvas":True,"numeric_values_compared":len(errors),"maximum_absolute_error":max(errors)}


def raster_check(native, rasterizer):
    """Check real vector renderer output at every nonmissing tile and across every tip-label row."""
    from PIL import Image, ImageChops
    svg=ET.parse(native/"figure.svg").getroot()
    ns="{http://www.w3.org/2000/svg}"
    png=native.parent/(native.name+".png")
    subprocess.run([rasterizer,"-o",png,native/"figure.svg"],check=True)
    with Image.open(png) as raw:
        im=raw.convert("RGB")
    tiles=[r for r in svg.findall(ns+"rect") if r.get("class")=="tile"]
    confirmed=0
    for r in tiles:
        if r.get("fill")=="none":continue
        x,y,w,h=map(float,(r.get(k) for k in ("x","y","width","height")))
        expected=tuple(bytes.fromhex(r.get("fill")[1:]))
        assert im.getpixel((int(x+w/2),int(y+h/2)))==expected
        confirmed+=1
    labels=[t for t in svg.findall(ns+"text") if t.get("class")=="tip-label"]
    cells=[]
    for lab in labels:
        x,y=map(float,(lab.get("x"),lab.get("y")))
        patch=im.crop((int(x),round(y-12),im.width,round(y+4)))
        box=ImageChops.difference(patch,Image.new("RGB",patch.size,"white")).getbbox()
        assert box and box[2]<patch.width
        cells.append(box)
    return {"width_pixels":im.width,"height_pixels":im.height,"tile_centres_with_original_rgb":confirmed,
            "visible_unclipped_label_rows":len(cells),"text_placed_beyond_heatmap":all(float(t.get("x"))>=max(float(r.get("x"))+float(r.get("width")) for r in tiles) for t in labels)}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","rscript","refs","work","output"):ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--rasterizer",default="rsvg-convert")
    ap.add_argument("--r-only",action="store_true")
    args=ap.parse_args();work=args.work; work.mkdir(exist_ok=True,parents=True)
    cases=[("muc5ac","MUC5AC",True,False,"branch.length",0,.1,.7),
           ("muc5b","MUC5B",True,False,"branch.length",0,.3,.65),
           ("muc5ac-right","MUC5AC",True,True,"branch.length",-1,.1,.7),
           ("muc5b-cladogram","MUC5B",False,False,"none",1,2,.5),
           ("edge","edge",True,False,"branch.length",2,.3,.7),
           ("source-types","mixed",True,False,"branch.length",0,.2,.8),
           ("numeric-logical","logical",True,False,"branch.length",0,.2,.8)]
    result={"status":"PASS","controls":[]}
    for name,symbol,ladder,right,lengths,shift,offset,width in cases:
        folder=work/name;folder.mkdir(exist_ok=True)
        if symbol=="edge":
            (folder/"tree.nwk").write_text("((a:1,b:2)pair:2,c:4,d)root:1;\n")
            write_table(folder/"metadata.tsv",[["label","species","event"],["a","alpha","X"],["a","DUP","BAD"],["c","gamma","Y"],["b","beta","Y"],["none","absent","Z"]])
            write_table(folder/"heatmap.tsv",[["tip","r1","r2"],["a","up","down"],["c","down","up"],["x","up","up"]])
            meta={"control":"constructed mixed branch lengths, multifurcation, duplicate metadata, and missing and unmatched heatmap labels"}
        elif symbol in ("mixed","logical"):
            (folder/"tree.nwk").write_text("((a:1,b:2):2,c:3,d:1);\n")
            write_table(folder/"metadata.tsv",[["label","species","event"],["a","alpha","01"],["b","beta","1"],
                       ["c","gamma","2"],["d","delta","NA"],["unused","zeta","unknown"]])
            matrix=[["label","whole","logical","measured"],["a","01","TRUE","1e-4"],["b","02","F","1e-3"],
                    ["c","01","T","1.00000"],["d","NA","NA","NA"],["unused","2","FALSE","2.0"]]
            if symbol=="mixed":
                for row,val in zip(matrix,["mixed","1","1","2","NA","not_measured"],strict=True):
                    row.append(val)
            write_table(folder/"heatmap.tsv",matrix)
            meta={"control":"source column typing before matching, repeated numeric codes, numeric/logical gathering, and missing values"}
        else:meta=prepare(args.refs,symbol,folder)
        direct=folder/"r";direct.mkdir(exist_ok=True)
        r_args=[args.rscript,"--vanilla",Path(__file__).with_name("native_oracle.R"),folder,direct,str(ladder).upper(),str(right).upper(),lengths,shift,offset,width]
        if not (direct/"source.pdf").exists():execute(r_args,folder/"source.log")
        if args.r_only:continue
        native=folder/("native-"+digest(args.jar)[:12])
        if not native.exists():
            execute(["java","-jar",args.jar,"ggtree","layout","--tree",folder/"tree.nwk","--metadata",folder/"metadata.tsv",
                     "--tip-label","species","--tip-colour","event","--heatmap",folder/"heatmap.tsv","--offset",offset,
                     "--width",width,"--ladderize",str(ladder).lower(),"--right",str(right).lower(),"--branch-length",
                     lengths,"--root-position",shift,"--out",native],folder/(native.name+".log"))
        result["controls"].append(dict(name=name,**meta,**comparisons(native,direct),decoded_svg=raster_check(native,args.rasterizer)))
    if not args.r_only:
        empty=work/"empty";empty.mkdir(exist_ok=True)
        (empty/"tree.nwk").write_text("(a:1,b:2);\n")
        write_table(empty/"metadata.tsv",[["label","species","event"],["a","alpha","X"],["b","beta","Y"]])
        write_table(empty/"heatmap.tsv",[["label","measurement"],["a","NA"],["b","NA"]])
        direct=empty/"original";direct.mkdir(exist_ok=True)
        proc=subprocess.run([args.rscript,"--vanilla",Path(__file__).with_name("native_oracle.R"),empty,direct,
                             "TRUE","FALSE","branch.length","0","0","1"],capture_output=True,text=True)
        message="Must request at least one colour from a hue palette"
        assert proc.returncode and message in proc.stderr
        native=empty/("native-"+digest(args.jar)[:12])
        if not native.exists():
            execute(["java","-jar",args.jar,"ggtree","layout","--tree",empty/"tree.nwk","--heatmap",empty/"heatmap.tsv",
                     "--out",native],empty/(native.name+".log"))
        svg=ET.parse(native/"figure.svg").getroot();ns="{http://www.w3.org/2000/svg}"
        tiles=[r for r in svg.findall(ns+"rect") if r.get("class")=="tile"]
        swatches=[r for g in svg.findall(ns+"g") for r in g.findall(ns+"rect") if r.get("class")=="legend-swatch"]
        assert len(tiles)==2 and all(t.get("fill")=="none" for t in tiles)
        assert len(swatches)==1 and swatches[0].get("data-value")=="No observed values" and swatches[0].get("fill")=="none"
        assert "All plotted heatmap cells are missing" in (native/"manifest.yaml").read_text()
        result["all_missing_logical_heatmap"]={"original_exit":proc.returncode,"original_error":message,"native_exit":0,
                "native_transparent_tiles":2,"explicit_native_warning":True,"native_empty_scale_label":"No observed values"}
        result["jar_sha256"]=digest(args.jar);result["release"]="3.2.1"
        result["source_scope"]="Complete publicly released Ensembl mammalian gene families containing the human loci. The paper's within-human haplotype trees are separate."
        args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
