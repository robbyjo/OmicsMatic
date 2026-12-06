"""Audit the P042 public thresholded regional excerpt and its independently printed breast tumor G-score landscape."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re

import fitz
import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def color(shape):
    return tuple(round(x,3) for x in shape["fill"] or [])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("matrix","published_pdf","figure_script","timing_script","out"):
        p.add_argument(name,type=Path)
    a=p.parse_args();a.out.mkdir()
    with a.matrix.open() as f: rows=list(csv.reader(f,delimiter="\t"))
    header=rows.pop(0)
    assert header[:6]==["total","Descriptor","chrom","start","end","gap"]
    assert len(set(header[6:]))==14 and len({r[1] for r in rows})==10
    src=a.figure_script.read_text();timing=a.timing_script.read_text()
    assert 'rowSums' in timing and 'ifelse(x==2, TRUE, FALSE)' in timing and 'gap  =end-start' in timing
    match=re.search(r"else if\(build == 'hg38'\).*?chr.lens = c\(([^)]*)\)",src,re.S)
    lengths=list(map(int,re.findall(r"\d+",match.group(1))))[:23]
    counts=[math.ceil(v/5000000) for v in lengths]
    assert sum(counts)==619
    doc=fitz.open(a.published_pdf);pg=doc[4];shapes=pg.get_drawings()
    fill=(.820,.826,.832)
    backgrounds=sorted([(s["rect"].x0,color(s)) for s in shapes if color(s) in (fill,(1,1,1))
                        and 68<s["rect"].x0<352 and .44<s["rect"].width<.47
                        and abs(s["rect"].y0-210.921)<.008 and abs(s["rect"].y1-220.204)<.008])
    assert len(backgrounds)==619
    tiles=[(c,i) for c,num in enumerate(counts,1) for i in range(num)]
    assert [x==fill for _,x in backgrounds]==[c%2==1 for c,_ in tiles]
    axis_x=np.array([x for x,_ in backgrounds])
    bins={}
    # The top and bottom background bars reach the printed +1 and -1 ticks.
    scale=220.204-210.921
    for kind,clr in (("Amp",(.710,.155,.212)),("Del",(.131,.324,.585))):
        values={}
        for s in shapes:
            rect=s["rect"]
            if color(s)!=clr or not (68<rect.x0<352 and .44<rect.width<.47):
                continue
            if abs((rect.y1 if kind=="Amp" else rect.y0)-220.204)>.01:continue
            idx=int(np.argmin(abs(axis_x-rect.x0)))
            assert abs(axis_x[idx]-rect.x0)<.005 and tiles[idx] not in values
            values[tiles[idx]]=rect.height/scale*(1 if kind=="Amp" else -1)
        bins[kind]=values
    cases=[];distribution=Counter()
    for row in rows:
        total,band,chrom,start,stop,gap=row[:6];start,stop,gap=map(int,(start,stop,gap))
        assert stop-start==gap and chrom.startswith("chr")
        cohort=list(map(int,row[6:]));levels=Counter(cohort)
        assert set(levels)<={0,1,2}
        distribution.update(cohort)
        idx=int(chrom[3:])
        touched=range((start-1)//5000000,(stop-1)//5000000+1)
        # Width below 0.01 printed point is indistinguishable from the baseline at this resolution.
        hit=sum(bins["Amp"].get((idx,k),0)*scale>.01 for k in touched)
        cases.append({"source_total":int(total),"visible":len(cohort),"high":levels[2],
                      "tiles":len(touched),"overlapping_nonzero_amp_tiles":hit})
    pub={"published_pdf_sha256":sha(a.published_pdf),"author_threshold_excerpt_sha256":sha(a.matrix),
         "source_rows":len(rows),"visible_sample_columns":len(header)-6,"threshold_cells":sum(distribution.values()),
         "observed_bin_counts":dict(sorted(distribution.items())),"all_wide_peak_spans_equal_end_minus_start":True,
         "source_totals_exceed_high_calls_in_excerpt":sum(v["source_total"]>v["high"] for v in cases),
         "minimum_source_total":min(v["source_total"] for v in cases),"maximum_source_total":max(v["source_total"] for v in cases),
         "maximum_excerpt_high_calls":max(v["high"] for v in cases),
         "published_figure":{"chromosomes":23,"autosome_tiles":sum(counts[:22]),"X_tiles":counts[22],
                             "bin_width_bp":5000000,"all_chromosome_boundaries_agree_with_author_hg38":True,
                             "total_tiles":len(tiles),"paper_bars_by_class":{k:len(z) for k,z in bins.items()},
                             "minimum_colored_amp_height_points":.01,"intervals_overlapping_visible_amplification":sum(c["overlapping_nonzero_amp_tiles"]>0 for c in cases),
                             "intervals_overlapping_only_visible_amplifications":sum(c["overlapping_nonzero_amp_tiles"]==c["tiles"] for c in cases),
                             "scope":"Compare whether each published threshold-matrix wide peak intersects a red printed 5-Mb G-score bar. Wide-peak boundaries and per-case threshold calls cannot be recovered from bars."},
         "figure_script_filters_chrX_after_tiling":'filter(!(CHROM %in% c("chrX", "chrY")))' in src}
    (a.out/"figure.json").write_text(json.dumps(pub,indent=2)+"\n")


if __name__=="__main__":
    main()
