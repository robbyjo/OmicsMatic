"""Read the five paired WGS/RNA tracks in Gao et al.'s released analysis.

Requires Pillow. Records are kept in the supplied private analysis directory.
The native and original interval comparators operate on these reconstructed
coordinates. A base-count comparison of the original unrounded tables requires
those tables themselves.
"""
import argparse
import base64
import csv
import hashlib
import io
import json
import re
from collections import Counter
from itertools import groupby
from pathlib import Path
from xml.etree import ElementTree as E
from zipfile import ZipFile


COLORS = {(205, 79, 57): "amp", (65, 105, 225): "del", (105, 139, 34): "loh",
          (250, 128, 114): "bamp", (135, 206, 235): "bdel"}
METHODS = ["DNA", "Numbat", "HoneyBADGER", "InferCNV", "CopyKAT"]
SAMPLES = ["47491_Primary", "27522_Relapse_2", "59114_Relapse_1", "37692_Primary", "58408_Primary"]
NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def tab(path, header, rows):
    with path.open("w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def runs(values):
    i = 0
    for value, elements in groupby(values):
        j = i + sum(1 for _ in elements)
        yield i, j, value
        i = j


def plot(notebook, cell):
    from PIL import Image
    encoded = next(x["data"]["image/png"] for x in notebook[cell]["outputs"] if "image/png" in x.get("data", {}))
    return Image.open(io.BytesIO(base64.b64decode(encoded))).convert("RGB")


def cells(path):
    with ZipFile(path) as xlsx:
        shared = ["".join(node.itertext()) for node in E.fromstring(xlsx.read("xl/sharedStrings.xml"))]
        root = E.fromstring(xlsx.read("xl/worksheets/sheet4.xml"))
        for row in root.findall(".//x:sheetData/x:row", NS):
            fields = {}
            for field in row.findall("x:c", NS):
                v = field.find("x:v", NS)
                if v is not None:
                    col = field.attrib["r"].rstrip("0123456789")
                    fields[col] = shared[int(v.text)] if field.get("t") == "s" else v.text
            yield fields


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--stage", type=Path, required=True)
    args = p.parse_args()
    refs, out = args.stage / "refs", args.stage / "derived"
    out.mkdir(exist_ok=True)
    notebook = json.loads((refs / "benchmark_bulk.ipynb").read_text())["cells"]
    original = plot(notebook, 43)
    assert original.size == (3450, 1500)
    assert "filter(method != 'Numbat-exp')" in "".join(notebook[43]["source"])
    assert all(name in "".join(notebook[42]["source"]) for name in METHODS)
    sizes = {r["CHROM"]: int(r["size"]) for r in csv.DictReader((args.stage / "work/chroms.tsv").open(), delimiter="\t")}
    pixels = original.load()
    # The bottom border of each facet contains a solid gray run between its edges.
    facets = [(a, b) for a, b, c in runs([pixels[x, 175] for x in range(original.width)])
              if c == (190, 190, 190) and b - a > 15]
    assert len(facets) == 22
    edges = [40.0] + [(left[1] + right[0] - 1) / 2 for left, right in zip(facets, facets[1:])] + [float(facets[-1][1]-1)]
    per_pixel = [sizes[str(i+1)] / (r-l) for i, (l, r) in enumerate(zip(edges, edges[1:]))]
    assert max(per_pixel) / min(per_pixel) < 1.06
    centers = [116, 158, 200, 242, 284]
    header = ["CHROM", "seg_start", "seg_end", "cnv_state"]
    regions = {}
    for sample_index, sample in enumerate(SAMPLES):
        for method_index, method in enumerate(METHODS):
            y = centers[method_index] + round(sample_index * 290.9)
            profile = []
            for i, (a, b) in enumerate(zip(edges, edges[1:])):
                chrom, start, end = str(i+1), round(a), round(b)
                scale = sizes[chrom] / (b-a)
                states = [COLORS.get(pixels[x, y]) for x in range(start, end)]
                assert states == [COLORS.get(pixels[x, y+1]) for x in range(start, end)]
                for lo, hi, state in runs(states):
                    if state:
                        profile.append([chrom, max(1, round((start+lo-a)*scale)+1),
                                        min(sizes[chrom], round((start+hi-a)*scale)), state])
            regions[sample, method] = profile
            tab(out / (sample + "-" + method + ".tsv"), header, profile)
    # Cell 133 prints five exact original WGS segments for chromosome 3 for one donor.
    # Unlike raster estimates these are the source nucleotide boundaries.
    src = notebook[133]["outputs"][0]["data"]["text/plain"]
    exact = []
    for line in src[1:6]:
        n, _, chrom, _, left, right, *_ = line.split()
        state = src[7+int(n)-1].split()[2]
        exact.append([chrom, int(left), int(right), state])
    sample = "58408_Primary"
    assert [r[3] for r in exact] == ["neu", "amp", "amp", "neu", "amp"]
    tab(out/"published-chr3-wgs.tsv", header, exact)
    tab(out/"published-chr3-rna.tsv", header, (r for r in regions[sample, "Numbat"] if r[0]=="3"))
    first = min(r[1] for r in regions[sample, "DNA"] if r[0]=="3" and r[3]=="amp")
    assert abs(first-exact[1][1]) < 2*per_pixel[2]
    # Raw numeric WGS technical callsets printed in the single-cell notebook. The
    # two displayed results of cell 35/42 can have stale state; record each as stored.
    single = json.loads((refs / "benchmark_sc.ipynb").read_text())["cells"]
    printed = []
    for cell in (35, 42):
        for k, x in enumerate(single[cell]["outputs"]):
            html="".join(x["data"]["text/html"])
            heads=re.findall(r"<th[^>]*>([^<]*)</th>",html.split("</tr>",1)[0])
            rr=[]
            for row in re.findall(r"<tr>(.*?)</tr>",html.split("<tbody>")[1],re.S):
                vv=[s.strip() for s in re.findall(r"<td[^>]*>(.*?)</td>",row,re.S)]
                if len(vv)==len(heads) and vv[0].isdigit():
                    a=dict(zip(heads,vv));rr.append([a["CHROM"],int(a["seg_start"]),int(a["seg_end"]),a["cnv_state"]])
            if rr: tab(out/f"printed-dna-{cell}-{k}.tsv",header,rr)
            printed.append(len(rr))
    genes = {r["gene"]: r for r in csv.DictReader((args.stage/"work/genes.tsv").open(), delimiter="\t")}
    clinical = list(cells(refs/"41467_2021_22804_MOESM4_ESM.xlsx"))
    axes = {name.replace("-", "_"):col for col,name in clinical[1].items() if name.replace("-", "_") in SAMPLES}
    assert len(axes)==5
    classifier = []
    for line in clinical[2:12]:
        label=line["B"]
        gene=label.split("-")[-1]
        chrom="".join(c for c in label.split("_")[1].split("-")[0] if c.isdigit())
        want="amp" if "Gain" in label or "Amp" in label else "del"
        if gene not in genes or genes[gene]["CHROM"]!=chrom: continue
        g=genes[gene];mid=(int(g["gene_start"])+int(g["gene_end"]))//2
        for sample,col in axes.items():
            source=line.get(col,"NA"); independent=any(x in source for x in ("WGS","WXS","FISH"))
            for method in ["DNA","Numbat"]:
                got=next((s for c,left,right,s in regions[sample,method] if c==chrom and left<=mid<=right),"neu")
                classifier.append([sample,gene,method,source,want,got,int(independent),int(got in (want,"b"+want))])
    tab(out/"original-molecular.tsv",["sample","gene","track","source","expected_direction","observed","independent_positive","same_direction"],classifier)
    counts={}
    for m in ("DNA","Numbat"):
        cases=[r for r in classifier if r[2]==m and r[6]]
        counts[m]={"independently_positive":len(cases),"same_direction":sum(r[7] for r in cases)}
    summary={"status":"PASS","source_commit":"bf181ad60fd6e7e10e1b0cf9041ac43be9864c41",
      "samples":len(SAMPLES),"genome_tracks":len(regions),"chromosome_facets_per_track":22,
      "mb_per_pixel_range":[round(min(per_pixel)/1e6,3),round(max(per_pixel)/1e6,3)],
      "source_precision_outputs":[0.992,0.983],"source_recall_outputs":[0.954,0.954],
      "exact_wgs_segments_on_chromosome_3":len(exact),"first_chromosome_3_amplification_boundary_error_bp":abs(first-exact[1][1]),
      "printed_dna_table_rows":printed,"molecular_marker_observations_per_method":len(classifier)//2,
      "independent_genomic_or_FISH_marker_assays":counts,
      "note":"The captured five-donor heatmap has genomic-resolution limits. The separately printed chromosome 3 source segments and signed marker assays have their own scopes."}
    (args.stage/"REVIEW-PUBLISHED.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__=="__main__": main()
