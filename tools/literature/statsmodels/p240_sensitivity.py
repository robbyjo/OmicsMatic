"""Check the effect of full categorical fits and terminal binomial information.

Run after p240_study.py using the same workbook, output and statsmodels 0.14.6.
"""
import argparse
from collections import defaultdict
from itertools import product
from math import exp, log, sqrt
from pathlib import Path
import numpy as np
import statsmodels
import statsmodels.api as sm
from scipy.stats import norm
from p240_study import counts
from study_workbook import read_sheet, read_table, write_table, write_json


def categorical_fits(workbook):
    output = defaultdict(list)
    for sheet, totals, pct in (("S1",(1464411,104516),("C","E")), ("S4",(326266,74266),("B","C"))):
        rows = read_sheet(workbook,sheet)
        for prefix, reference in (("Ethnoracial_","Ethnoracial_White"),("SmokingStatus_","SmokingStatus_Never")):
            cats = {node.get("A") or node.get("B",""):(idx,node) for idx,node in rows.items()
                    if (node.get("A") or node.get("B","")).startswith(prefix)}
            labels = [reference] + [key for key in cats if key != reference]
            assignments = []
            for col,total in zip(pct,totals):
                options = [counts(cats[label][1][col],total) for label in labels]
                assignments.append([a for a in product(*options) if sum(a)==total])
            levels = 1 + len(labels[1:])
            design = np.repeat(np.eye(levels),2,axis=0)
            design[:,0] = 1
            for neg,pos in product(*assignments):
                freq = [v for pair in zip(neg,pos) for v in pair]
                fit = sm.GLM([0,1]*levels, design, family=sm.families.Binomial(),freq_weights=freq).fit()
                if not fit.converged:
                    raise RuntimeError((sheet,prefix))
                for j,level in enumerate(labels[1:],1):
                    row,_=cats[level]
                    output[sheet,row].append(float(fit.pvalues[j]))
    return output


def check(workbook,out):
    if statsmodels.__version__ != "0.14.6":
        raise RuntimeError("The comparison requires statsmodels 0.14.6.")
    cats=categorical_fits(workbook)
    grouped=defaultdict(list)
    for r in read_table(out/"points.tsv"):
        grouped[r["model"]].append(int(r["n"]))
    original=read_table(out/"publication.tsv")
    trace=[]
    for r in original:
        sheet,row=r["sheet"],int(r["excel_row"])
        analytic=[]
        for k in range(1,int(r["candidate_count"])+1):
            a,b,c,d=grouped[f"{sheet}-R{row}-{k}"]
            beta=log(a*d/(b*c))
            se=sqrt(sum(1/n for n in (a,b,c,d)))
            analytic.append(float(2*norm.sf(abs(beta/se))))
        papers=float(r["p_published"])
        tolerance=max(1e-300,2e-5*papers)
        item=dict(sheet=sheet,excel_row=row,analytic_p_min=min(analytic),analytic_p_max=max(analytic),
                  analytic_range_match=int(min(analytic)-tolerance<=papers<=max(analytic)+tolerance),
                  categorical_assignments="",full_categorical_p_min="",full_categorical_p_max="",
                  full_categorical_range_match="")
        if (sheet,row) in cats:
            ps=cats[sheet,row]
            item.update(categorical_assignments=len(ps),full_categorical_p_min=min(ps),full_categorical_p_max=max(ps),
                        full_categorical_range_match=int(min(ps)-tolerance<=papers<=max(ps)+tolerance))
        trace.append(item)
    write_table(out/"sensitivity.tsv",trace[0].keys(),trace)
    result={"analytic_matches":sum(r["analytic_range_match"] for r in trace),"analytic_total":len(trace),
            "analytic_mismatch_rows":[[r["sheet"],r["excel_row"]] for r in trace if not r["analytic_range_match"]],
            "full_categorical_matches":sum(r["full_categorical_range_match"] for r in trace if r["categorical_assignments"]),
            "full_categorical_total":len(cats),
            "full_categorical_mismatch_rows":[[r["sheet"],r["excel_row"]] for r in trace if r["full_categorical_range_match"]==0]}
    write_json(out/"sensitivity-summary.json",result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    check(a.workbook,a.output)
