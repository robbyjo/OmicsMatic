"""Compare study summaries to the SVG, stock marker tables, and stock R graphics objects."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

R_EXPORT="""
e=new.env()
load(commandArgs(TRUE)[1], e)
x=e$metal
stopifnot(isTRUE(all.equal(x$pos*1e6, as.numeric(x$pos_int))))
write.table(data.frame(position=x$pos_int, score=sprintf("%.17g",x$P.value), diamond=x$pch==23),
            file=commandArgs(TRUE)[2],quote=FALSE,sep="\\t",row.names=FALSE)
"""

def table(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(stage,name,info):
    direct=stage/"direct"/name/info["rsid"]
    native=stage/"native"/name
    original=stage/"packaged-original"/name
    for d in (native,original):
        assert json.loads((d/"analysis-status.json").read_text())["exit_code"]==0
    source=table(stage/"panels"/name/"region.tsv")
    native_rows=table(native/"points.tsv")
    assert len(native_rows)==len(source)
    max_native=0.
    positions=defaultdict(list)
    for n,r in zip(native_rows,source):
        assert all(n[k]==r[k] for k in ("variant","chromosome","position"))
        assert float(n["input_value"])==float(r["p"])
        assert (n["is_lead"].lower()=="true")==(n["variant"]==info["lead"])
        score=-math.log10(float(r["p"]))
        max_native=max(max_native,abs(float(n["neg_log10_p"])-score))
        positions[int(r["position"])].append(score)
    groups=[v for v in ET.parse(native/"region.svg").iter() if "data-variant" in v.attrib]
    assert Counter(v.get("data-variant") for v in groups)==Counter(r["variant"] for r in source)
    assert [v.get("data-variant") for v in groups if v.get("class")=="lead"]==[info["lead"]]
    raw=next(direct.glob("temp_metal_*.txt"))
    assert raw.read_bytes()==(original/"markers.tsv").read_bytes()
    assert (original/"genes.tsv").read_bytes()==next(direct.glob("refflat_in_region_*.txt")).read_bytes()
    assert len(table(original/"recombination.tsv"))==0
    assert (original/"locus.pdf").read_bytes()[:5]==next(direct.glob("*.pdf")).read_bytes()[:5]==b"%PDF-"
    dest=stage/"r-export"/(name+".tsv")
    dest.parent.mkdir(exist_ok=True)
    subprocess.run(["Rscript","--vanilla","-e",R_EXPORT,str(direct/"end.Rdata"),str(dest)],check=True)
    obs=defaultdict(list)
    rvals=table(dest)
    for r in rvals:
        obs[int(r["position"])].append(float(r["score"]))
    assert {k:len(v) for k,v in obs.items()}=={k:len(v) for k,v in positions.items()}
    max_stock=max(abs(a-b) for pos in obs for a,b in zip(sorted(positions[pos]),sorted(obs[pos])))
    assert [int(r["position"]) for r in rvals if r["diamond"]=="TRUE"]==[info["lead_pos"]]
    assert max(max_stock,max_native)<1e-10
    return dict(input_rows=len(source),distinct_positions=len(positions),rendered_svg_markers=len(groups),
                native_highlight=info["lead"],plotted_original_r_rows=len(rvals),
                original_diamond_position=info["lead_pos"],max_abs_delta_native_neglog10=max_native,
                max_abs_delta_original_neglog10=max_stock,direct_vs_packaged_stock_marker_bytes_equal=True,
                direct_vs_packaged_genes_bytes_equal=True,original_marker_table_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                original_gene_table_rows=len(table(original/"genes.tsv")),missing_population_ld=True,original_recombination_rows=0)


if __name__=="__main__":
    stage=Path(sys.argv[1])
    panel=json.loads((stage/"panels"/"panels.json").read_text())
    print(json.dumps({n:check(stage,n,i) for n,i in panel.items()},indent=2))
