"""Reconstruct published human AD/PD and RA/T1D summary statistics and independent GLS fits.

Run in a private working directory. Inputs are the specified publisher article tables.
All allele-specific results remain in that directory; the aggregate is publishable.
"""
import argparse
import csv
import hashlib
import json
import math
from html.parser import HTMLParser
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import numpy as np
from scipy.stats import chi2, norm


class HtmlTables(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tables = []
        self.table = self.row = None
        self.in_cell = False

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.table = []
            self.tables.append(self.table)
        elif tag == "tr" and self.table is not None:
            self.row = []
            self.table.append(self.row)
        elif tag in ("th", "td") and self.row is not None:
            self.row.append("")
            self.in_cell = True

    def handle_endtag(self, tag):
        if tag == "table":
            self.table = self.row = None
        if tag == "tr":
            self.row = None
        if tag in ("th", "td", "tr", "table"):
            self.in_cell = False

    def handle_data(self, data):
        if self.in_cell:
            self.row[-1] += data


def number(s):
    return float(re.sub(r"\s+", "", s).replace("×10", "E").replace("·10", "E").replace("−", "-"))


def gls(values, r):
    b, s = np.array(values).reshape(-1, 2).T
    v = np.outer(s, s) * np.array([[1., r], [r, 1.]])
    one = np.ones(len(s))
    w = np.linalg.solve(v, one)
    var = 1. / w.sum()
    effect = b @ w * var
    se = math.sqrt(var)
    z = effect / se
    d = b - effect
    q = d @ np.linalg.solve(v, d)
    return [effect, var, se, z, 2*norm.sf(abs(z)), q, len(s)-1, chi2.sf(q,len(s)-1)]


def write(path, rows, header=None):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        if header:
            w.writerow(header)
        w.writerows(rows)


def jats(path, table):
    wrap = ET.parse(path).find(".//table-wrap[@id='" + table + "']")
    return [["".join(c.itertext()).strip().replace("–", "-") for c in row.findall("td")]
            for row in wrap.findall(".//tbody/tr")]


def summarize(records):
    d = np.array(records)
    return dict(min=float(d.min()), median=float(np.median(d)), max=float(d.max()))


def compare(pairs):
    return dict(n=len(pairs), max_abs=max(abs(a-b) for a,b in pairs),
                max_abs_log10=max(abs(math.log10(a)-math.log10(b)) for a,b in pairs),
                threshold_decisions={str(t):sum((a<t)==(b<t) for a,b in pairs) for t in [0.05, 5e-8, 2.5e-8]})


def run(directory, mode, ids, studies, shared, effects, paper, orig, extra):
    directory.mkdir()
    counts = list(studies.values())
    (a,b),(c,d) = counts
    corr = shared * math.sqrt(a*c/(b*d)) / math.sqrt((a+b)*(c+d))
    write(directory/"studies.tsv", list(zip(studies.keys(),[a,c],[b,d])), ["study","cases","controls"])
    write(directory/"overlap.tsv", [[*studies.keys(),0,shared]], ["study1","study2","shared_cases","shared_controls"])
    write(directory/"input.tsv", [[i,*row] for i,row in zip(ids,effects)])
    write(directory/"cor.txt", [[1,corr],[corr,1]])
    write(directory/"identity.txt", [[1,0],[0,1]])
    result = dict(rows=len(ids),studies=studies,shared_controls=shared,correlation=corr,profiles={})
    for name,r in [("correlated",corr),("independent",0.)]:
        vals=[gls(row,r) for row in effects]
        write(directory/(name+".tsv"), [[i,*v] for i,v in zip(ids,vals)],
              ["variant","beta","variance","se","z","p","q","q_df","q_p"])
        command=["bash", str(orig/"RE2C.bash"),"--input",str(directory/"input.tsv"),
                 "--cor",str(directory/("cor.txt" if r else "identity.txt")),"--output",
                 str(directory/("original-"+name)),"--threads","1"]
        with (directory/(name+".log")).open("w") as f:
            subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,check=True)
        lines=(directory/("original-"+name+".txt")).read_text().splitlines()
        original=[dict(zip(lines[0].split(),row.split())) for row in lines[1:]]
        assert len(vals)==len(original) and [row["rsID"] for row in original]==ids
        pairs=[(v[4],float(o["LSp"])) for v,o in zip(vals,original)]
        assert max(abs(math.log(x/y)) for x,y in pairs)<1e-9
        out=dict(original_ls=compare(pairs),rounded_original_beta_matches=sum(round(float(v[0]),2)==float(o["LSs"]) for v,o in zip(vals,original)),
                 rounded_original_variance_matches=sum(round(float(v[1]),2)==float(o["LSse"]) for v,o in zip(vals,original)),
                 ls_nominal=sum(v[4]<.05 for v in vals),ls_at_2_5e_8=sum(v[4]<2.5e-8 for v in vals),
                 original_re2c_at_2_5e_8=sum(float(o["RE2Cp"])<2.5e-8 for o in original))
        result["profiles"][name]=out
        if name!="correlated":continue
        if mode=="neuro":
            out["lee_printed_ls"]=compare([(v[4],number(paper[i][7])) for i,v in zip(ids,vals)])
            out["lee_printed_re2c"]=compare([(float(o["RE2Cp"]),number(paper[i][10])) for i,o in zip(ids,original)])
            out["source_heterogeneity_followup_additional_at_2_5e_8"]=sum(v[4]>=2.5e-8 and float(o["RE2Cp"])<2.5e-8 for v,o in zip(vals,original))
            out["printed_heterogeneity_followup_additional_at_2_5e_8"]=sum(number(t[7])>=2.5e-8 and number(t[10])<2.5e-8 for t in paper.values())
            out["moskvina_published_ls"]=compare([(v[4],number(extra[i][6])) for i,v in zip(ids,vals)])
        else:
            for label,rows in [("individual_robust",paper),("summary_robust",extra)]:
                out[label]=dict(odds_ratio_absolute_difference=summarize([abs(math.exp(v[0])-number(t[2])) for v,t in zip(vals,rows)]),
                    odds_ratio_se_absolute_difference=summarize([abs(math.exp(v[0])*v[2]-number(t[3])) for v,t in zip(vals,rows)]),
                    pvalue=compare([(v[4], number(t[4])) for v,t in zip(vals,rows)]))
                out[label]["source_test"]="robust trend/score for raw participant table; summary table is Wald-based"
    return result


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--original",type=Path,required=True)
    a=p.parse_args()
    root=a.root.resolve()
    r=root/"refs"
    m={row[3]:row for row in jats(r/"PMC5978422-eutils.xml","T1") if len(row)==12 and row[4]}
    l={row[2]:row for row in jats(r/"PMC5870848.xml","btx242-T2") if len(row)==11}
    assert len(m)==28 and len(l)==25 and set(m)-set(l)=={i for i,t in m.items() if 1 in [number(t[7]),number(t[9])]}
    neuro=[]
    fields_differ=[]
    for i,t in l.items():
        v=m[i]
        fields_differ.extend((i,j) for j,k in [(3,7),(4,8),(5,9),(6,10)] if number(t[j])!=number(v[k]))
        vals=[]
        for loc in [9,7]:
            b=math.log(number(v[loc]))
            vals.extend([b, abs(b/norm.isf(number(v[loc+1])/2))])
        neuro.append(vals)
    h=HtmlTables()
    h.feed((r/"PMC2790578-pmc.html").read_text())
    ts=[[r for r in t if len(r)>1 and r[1].strip().startswith("rs")] for t in h.tables]
    inputs,individual,summary=[t for t in ts if len(t)==8]
    assert [(t[0].replace(" ",""),t[1]) for t in individual]==[(t[0].replace(" ",""),t[1]) for t in summary]
    def idnorm(r):
        # T8/T9 print rs1176123 in the 7q32 row. T7 gives rs11761231.
        return "rs11761231" if r[:2]==["7q32","rs1176123"] else r[1]
    assert [idnorm(i) for i in inputs]==[idnorm(i) for i in summary]
    wt=[]
    for t in inputs:
        wt.append([math.log(number(t[2])),number(t[3])/number(t[2]),math.log(number(t[5])),number(t[6])/number(t[5])])
    result=dict(status="PASS_WITH_PUBLISHED_ROUNDING_AND_MODEL_DIFFERENCES",source_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [r/"PMC5870848.xml",r/"PMC5978422-eutils.xml",r/"PMC2790578-pmc.html"]},
        neuro_original_rows=len(m),neuro_excluded_rounded_unit_or=len(m)-len(l),neuro_method_input_fields_disagree=len(fields_differ),
        neuro_method_input_fields_compared=len(l)*4,
        neuro=run(root/"neuro","neuro",list(l),{"AD":(3177,7277),"PD":(5333,12298)},5571,neuro,l,a.original,m),
        wtccc=run(root/"wtccc","wtccc",[i[1] for i in inputs],{"RA":(1860,2938),"T1D":(1963,2938)},2938,wt,individual,a.original,summary))
    (root/"REVIEW-DIRECT.json").write_text(json.dumps(result,indent=2,default=lambda v:v.item())+"\n")


if __name__=="__main__":
    main()
