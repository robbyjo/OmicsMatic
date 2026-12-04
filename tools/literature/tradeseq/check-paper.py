"""Compare the CLI with the original P008 selection rules on all ten deposited sheets."""
from pathlib import Path
import csv
import json
import math
import subprocess
import argparse

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--compare-existing",action="store_true")
args=parser.parse_args()

def read(path):
    with open(path,encoding="utf8") as handle:
        return list(csv.DictReader(handle,delimiter="\t"))

def value(row,key):
    return float(row[key]) if row[key] not in {"","NA"} else math.nan

cases = {"5-1":"emergence","5-2":"emergence","5-3":"emergence","7-1":"mullerian-axis",
         "7-2":"mullerian-axis","7-3":"mullerian-axis","7-4":"mullerian-axis","7-5":"wolffian-axis",
         "8-1":"fallopian-axis","8-2":"epididymal-axis"}
results={}
members={}
for case,profile in cases.items():
    src=Path(f"paper-tables/table{case}.tsv")
    dst=Path("select-"+case)
    if not args.compare_existing:
        subprocess.run(["java","-jar","omicsmatic-0.4.1.jar","tradeseq","--profile",profile,
                    "--statistics",str(src),"--out",str(dst)],check=True)
    rows=read(src)
    rows_sig=[r for r in rows if value(r,"pvalue")<.001]
    if profile=="emergence":
        expected=[]
        for row in rows_sig:
            if not value(row,"waldStat")>100: continue
            for k,others,ceiling in [(1,(2,3),300),(2,(1,3),150),(3,(1,2),300)]:
                if (value(row,f"waldStat_{k}")>=150 and value(row,f"pvalue_{k}")<.0001 and
                    all(value(row,f"waldStat_{j}")<ceiling for j in others)):
                    expected.append((row["gene"],f"lineage{k}"))
    else:
        if profile=="mullerian-axis": hits=[r for r in rows_sig if value(r,"waldStat")>500]
        elif profile=="wolffian-axis": hits=[r for r in rows_sig if value(r,"meanLogFC")>.5]
        else: hits=[r for r in rows_sig if value(r,"meanLogFC")>.5 and value(r,"waldStat")>80]
        if profile!="epididymal-axis": hits.sort(key=lambda r:-value(r,"waldStat"))
        expected=[(r["gene"],"axis") for r in hits]
    actual=[(r["gene"],r["selection"]) for r in read(dst/"results/selected.tsv")]
    assert actual==expected,case
    results[case]=dict(profile=profile,input_rows=len(rows),selected_rows=len(actual),ordered_matches=True,
                       missing_global_statistics=sum(not math.isfinite(value(r,"pvalue")) for r in rows))
    if case=="5-1": members={k:{g for g,l in actual if l==f"lineage{k}"} for k in (1,2,3)}
    if case in ("5-2","5-3"):
        k=3 if case=="5-2" else 2
        author={r["gene"] for r in rows}
        results[case]["vs_primary_table"]=dict(expected_lineage=k,shared=len(author&members[k]),
                 only_published=len(author-members[k]),only_primary=len(members[k]-author))
    if case=="8-2":
        by_effect=[r for r in rows_sig if value(r,"meanLogFC")>.5]
        observed=[len(rows_sig),len(by_effect),len(expected)]
        assert observed==[2672,777,338]
        results[case]["deposited_table_after_each_filter"]=observed
        results[case]["saved_notebook_after_each_filter"]=[2672,1266,485]
        results[case]["discrepancy"]="The available table and notebook outputs disagree after the meanLogFC filter."
Path("paper-comparison.json").write_text(json.dumps(results,indent=2)+"\n")
