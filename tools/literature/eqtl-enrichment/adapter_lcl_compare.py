"""Compare the packaged GM12878 eQTL benchmark with a separately launched original workflow, retaining all numerical cells."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

from adapter_lcl_inputs import METHOD,digest


def contents(p):
    return gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes()


def compare(ref,got):
    a,b=contents(ref),contents(got)
    def read(data):
        rows=csv.reader(io.StringIO(data.decode()),delimiter="\t")
        return next(rows),list(map(tuple,rows))
    head,left=read(a)
    right_head,right=read(b)
    if head!=right_head or Counter(left)!=Counter(right):
        raise ValueError("Original scientific table fields differ: "+str(ref))
    labels=finite=nonfinite=0
    for row in left:
        for key,val in zip(head,row):
            if key in ("GTExTissue","Biosample","method"):
                labels+=1
            elif val in ("","NaN","NA","Inf","-Inf"):
                nonfinite+=1
            else:
                if not math.isfinite(float(val)):
                    raise ValueError((key,val))
                finite+=1
    return dict(rows=len(left),finite=finite,nonfinite_or_missing=nonfinite,labels=labels,row_order_identical=left==right,
                decompressed_bytes_identical=a==b,decompressed_sha256=hashlib.sha256(a).hexdigest())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("direct","packaged","panel","jar","out","background"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jar-sha",required=True)
    o=p.parse_args();assert digest(o.jar)==o.jar_sha
    summ=json.loads((o.packaged/"original-summary.json").read_bytes())
    status=json.loads((o.packaged/"analysis-status.json").read_bytes())
    assert status["status"]=="completed-with-warnings" and status["exit_code"]==0
    assert "nonfinite" in (o.packaged/"WARNINGS.md").read_text()
    panel=json.loads((o.panel/"panel.json").read_bytes())
    assert panel["eqtl"]["regional_LCL_rows"]==118 and panel["annotation"]["regional_rows"]==307995
    checks={t:compare(o.direct/t,o.packaged/"original"/t) for t in summ["tables"]}
    totals={k:sum(r[k] for r in checks.values()) for k in ("rows","finite","nonfinite_or_missing","labels")}
    assert len(checks)==10 and totals["rows"]==12720
    branch="results/"+METHOD+"/"
    anchors={}
    for file in ("enrichmentTables/enrichmentTable.0to30000Kb.tsv","recallTables/recallTable.byDistance.tsv"):
        with (o.direct/branch/file).open() as f:
            anchor,=[r for r in csv.DictReader(f,delimiter="\t") if r["GTExTissue"]=="LCL" and r["Biosample"]=="GM12878" and r["distance_max"]=="30000"]
        anchors[file]=anchor
    paper={name:[r for r in rows if r["distance_max"]=="30000"] for name,rows in panel["published_genomewide_anchors"].items()}
    result=dict(status="PASS",jar_sha256=o.jar_sha,source_commit=summ["source_commit"],method=METHOD,
        biosample="GM12878",matched_tissue="LCL",chromosome="chr22",score_column="E2G.Score.qnorm",threshold=0.177,
        raw_annotation=panel["annotation"],raw_eqtl=panel["eqtl"],background_sha256=digest(o.background),
        regional_source_metrics=anchors,published_genomewide_metrics=paper,quantitative_tables=checks,totals=totals,
        original_missing_metric_warning=True,scope="Published scored intervals and fine-mapped eQTLs on one chromosome. The common-variant background is an independent European 1000 Genomes Phase 3 population panel; genome-wide published results use the authors' full background.")
    o.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")

if __name__=="__main__":
    main()
