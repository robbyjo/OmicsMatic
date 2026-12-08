"""Audit and cross-check the original executed lung and thymus notebooks without exporting cell data."""
import argparse
from collections import Counter
import hashlib
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import re

CATEGORIES=("Exact Match","Child Match","Parent Match","Sibling Match","No Match")


class Table(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows=[]
        self.reading=False
    def handle_starttag(self, tag, attrs):
        if tag=="tr": self.row=[]
        if tag in ("td","th"): self.reading=True;self.value=""
    def handle_data(self,data):
        if self.reading:self.value+=data
    def handle_endtag(self,tag):
        if tag in ("th","td") and self.reading:
            self.row.append(self.value.strip());self.reading=False
        if tag=="tr":self.rows.append(self.row)


def cells(path, i):
    c=json.loads(path.read_bytes())["cells"][i]
    payload=[o["data"]["text/html"] for o in c["outputs"] if "text/html" in o.get("data",{})]
    assert len(payload)==1
    t=Table();t.feed("".join(payload[0]))
    return t.rows


def counts(table,i):
    header=table[0][1:]
    assert set(header)==set(CATEGORIES)
    out={}
    for row in table[1:]:
        assert len(row)==len(header)+1
        label=row[0]
        assert label not in out
        if i=="strata":
            m=re.fullmatch(r"(\d+) \(n=(\d+)\)",label)
            assert m
            score,n=map(int,m.groups())
            # Display contains six decimals. Match to a unique integer count within roundoff.
            values=[]
            for x in row[1:]:
                ncount=round(float(x)*n)
                assert abs(float(x)-ncount/n)<=5.000001e-7 and n<1000000
                values.append(ncount)
            assert sum(values)==n
            out[score]=dict(zip(header,values))
        else:
            values=[0 if x.lower() in ("nan","") else int(float(x)) for x in row[1:]]
            assert all(v>=0 for v in values)
            out[label]=dict(zip(header,values))
    return out


def audit(stage):
    result={}
    for key,score_i,method_i in [("lungFig",71,92),("thymFig",55,75)]:
        path=stage/"private"/(key+".ipynb")
        strata=counts(cells(path,score_i),"strata")
        methods=counts(cells(path,method_i),"methods")
        total={c:sum(r[c] for r in strata.values()) for c in CATEGORIES}
        consensus=methods["consensus_ontology_accuracy_annotated"]
        census={k:sum(row.values()) for k,row in methods.items()}
        assert len(set(census.values()))==1
        assert sum(total.values())==sum(consensus.values())
        delta={k:total[k]-consensus[k] for k in CATEGORIES}
        record=dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),total=sum(total.values()),
                    score_strata=strata,method_counts=methods,category_totals_from_score_strata=total,
                    method_minus_strata={k:-v for k,v in delta.items()},
                    per_method_complete_denominator=True,
                    score_figure_cell=score_i,method_figure_cell=method_i,
                    consensus_cross_table_equal=not any(delta.values()))
        if key=="lungFig":
            majority=counts(cells(path,52),"strata")
            totals={c:sum(r[c] for r in majority.values()) for c in CATEGORIES}
            assert sum(totals.values())==record["total"]
            record["plain_majority_score_strata_for_ontology_accuracy"]=majority
            record["majority_strata_total_minus_ontology_strata_total"]={k:totals[k]-total[k] for k in CATEGORIES}
            # Independently stored exact counts per published consensus label and numerical score.
            tab=cells(path,121)
            ix=[int(x) if x.isdigit() else 0 for x in tab[0]]
            bins=Counter()
            for row in tab[1:]:
                if len(row)!=len(ix) or row[0]=="popv_prediction":continue
                for j,k in enumerate(ix):
                    if k:bins[k]+=int(row[j])
            assert {k:sum(v.values()) for k,v in strata.items()}==dict(bins)
            record["separately_stored_lung_cell_type_by_score_margins_equal"]=True
        result[key]=record
    target=stage/"private"/"figure-benchmarks.json"
    target.write_text(json.dumps(dict(status="PASS",studies=result,source="Archived executed Jupyter outputs, six-decimal figure proportions uniquely reversed using each displayed denominator. Source-reported and regenerated margins and any category discrepancies are retained independently."),indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",type=Path)
    audit(ap.parse_args().stage)
