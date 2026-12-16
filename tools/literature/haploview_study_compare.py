"""Compare complete stock, adapter, Java, and rendered-map outputs in the private paper stage."""
import argparse
import csv
import hashlib
import itertools
import json
import re
import statistics
from pathlib import Path
from xml.etree import ElementTree as ET


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def map_check(panel, phase, expected, markers):
    original = ET.parse(panel/("direct-"+phase)/"result.LD.SVG")
    native = panel/("plot-"+phase)
    cells = read(native/"map-cells.tsv")
    axes = read(native/"map-markers.tsv")
    polys=original.findall(".//{*}polygon")
    texts=original.findall(".//{*}text")
    ids=[i["marker"] for i in axes]
    if ids != markers or [x.text for x in texts[:len(ids)]]!=ids:
        raise ValueError("Marker order")
    labels={(int(t.get("x")),int(t.get("y"))):t.text for t in texts[2*len(ids):]}
    if not len(cells)==len(polys)==len(expected):
        raise ValueError("Map denominator")
    stock_fills=stock_labels=0
    for poly,row,pair in zip(polys,cells,expected):
        if (row["L1"],row["L2"])!=(pair["L1"],pair["L2"]):
            raise ValueError("Pair order")
        pts=list(map(int,poly.get("points").split()))
        x,y=(sum(pts[::2])//4,sum(pts[1::2])//4)
        style=poly.get("style",""); rgb=re.search(r"fill:rgb\((\d+),(\d+),(\d+)\)",style)
        color=("#%02x%02x%02x"%tuple(map(int,rgb.groups()))) if rgb else next((c for n,c in {"white":"#ffffff","silver":"#c0c0c0","gray":"#808080","black":"#000000"}.items() if "fill:"+n+";" in style),"#000000")
        label=labels.pop((x-3,y+6),None)
        if label is None:label=labels.pop((x-7,y+6),"")
        stock_fills += color == row["fill"].lower()
        stock_labels += label == row["label"]
    if labels or stock_fills!=len(polys) or stock_labels!=len(polys):
        raise ValueError((panel,phase,stock_fills,stock_labels,len(polys),len(labels)))
    highlighted=[i["marker"] for i in axes if i["highlighted"]=="true"]
    if highlighted != (["rs10494217"] if panel.parent.name=="P192" else []):
        raise ValueError("Focal annotation")
    return dict(map_cells=len(polys),map_stock_svg_fills_equal=stock_fills,map_stock_svg_labels_equal=stock_labels,
                map_highlighted=highlighted, saved_formats=["svg","png"])


def group(panel, details):
    markers=[z.split()[0] for z in (panel/"markers.info").read_text().splitlines()]
    groups=dict(details)
    for phase in ("phased","unphased"):
        direct=panel/("direct-"+phase)/"result.LD"
        stock=read(direct)
        want=groups["expected_pairs"]
        nfile=panel/("native-"+phase)/"pairs.LD";afile=panel/("adapter-"+phase)/"result.LD"
        if len(stock)!=want or digest(nfile)!=digest(afile) or digest(direct)!=digest(nfile):
            raise ValueError((panel,phase,"LD tables"))
        for mode in ("native","adapter","plot"):
            f=panel/(mode+"-"+phase)
            if json.loads((f/"analysis-status.json").read_text()).get("exit_code")!=0 or not (f/"manifest.yaml").is_file():
                raise ValueError(f)
        mode=dict(pairs=want,native_equal_pairs=want,adapter_equal_pairs=want,
                  direct_native_adapter_byte_identical=True,ld_sha256=digest(direct))
        mode.update(map_check(panel,phase,stock,markers))
        r2=[float(z["r^2"]) for z in stock]
        if panel.parent.name=="P192":
            focal=[float(z["r^2"]) for z in stock if "rs10494217" in (z["L1"],z["L2"])]
            mode.update(mean_r2=statistics.mean(r2),median_r2=statistics.median(r2),
                        focal_pairs=len(focal),mean_focal_r2=statistics.mean(focal),r2_ge_0_8=sum(q>=.8 for q in r2))
        elif panel.parent.name=="P193":
            mode.update(figure_pair_r2=r2[0],figure_pair_dprime=float(stock[0]["D'"]),figure_pair_LOD=float(stock[0]["LOD"]))
        else:
            focus={z["L1"] if z["L2"]=="rs4134826" else z["L2"]: float(z["r^2"]) for z in stock if "rs4134826" in (z["L1"],z["L2"])}
            assert len(focus)==8
            mode.update(registered_proxy_pairs=len(focus),registered_proxy_pairs_r2_gt_0_8=sum(x>.8 for x in focus.values()),
                        minimum_registered_proxy_r2=min(focus.values()),maximum_registered_proxy_r2=max(focus.values()),
                        figure_pair_r2=focus["rs2335521"])
        groups[phase]=mode
    return groups


def anchor_comparison(s, figure):
    cells={(int(r["ordinal1"]),int(r["ordinal2"])):r for r in read(s/"P192-private-figure-cells.tsv")}
    result={}
    for p in sorted((s/"study/P192").iterdir()):
        lookup={(r["L1"],r["L2"]):float(r["r^2"]) for r in read(p/"direct-phased/result.LD")}
        key=("METSIM" if p.name.startswith("FIN") else "UKB")+"_grayscale_r2"
        values=[]
        focal=[]
        for a,b in itertools.combinations(figure["anchors"],2):
            ref=lookup[a["marker"],b["marker"]]
            est=float(cells[a["ordinal"],b["ordinal"]][key])
            values.append((ref,est))
            if 23 in (a["ordinal"],b["ordinal"]):
                focal.append(dict(other_marker=b["marker"] if a["ordinal"]==23 else a["marker"],
                                  reference_r2=ref,figure_grayscale_inferred_r2=est))
        result[p.name]={"optically_matched_candidate_pairs":len(values),"mean_absolute_difference":statistics.mean(abs(v-w) for v,w in values),
                        "pearson":statistics.correlation(*zip(*values)),"focal_anchor_candidates":focal}
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("stage",type=Path);ap.add_argument("package",type=Path)
    args=ap.parse_args();s=args.stage
    counts=json.loads((s/"panel-summary.json").read_text())
    counts.update(json.loads((s/"supplement-panel-summary.json").read_text()))
    packagesha=digest(args.package)
    for paper in ["P192","P193"]:
        def evaluate(key):
            return {n:group(s/"study"/key/n,x) for n,x in counts[key]["groups"].items()}
        report={"validation_jar_sha256":packagesha,"reference":"Phase 3 GRCh38 2016 rsID remap, frozen 2,504-sample subset",
                "groups":evaluate(paper),"interval_records":counts[paper]["interval_records"]}
        if paper=="P192":
            fig=json.loads((s/"summary/P192-FIGURE.json").read_text())
            report["optically_matched_candidate_comparison"]=anchor_comparison(s,fig)
        else:
            report["table_s2_groups"]=evaluate("P193-S2")
            report["supplement_interval_records"]=counts["P193-S2"]["interval_records"]
        save(s/"summary"/(paper+"-RESULTS.json"),report)


if __name__=="__main__":main()
