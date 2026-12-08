"""Recover P009's actually printed two-method tests and complete reported directional gene lists."""
import argparse
import csv
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re


class Table(HTMLParser):
    def __init__(self):
        super().__init__(); self.rows=[]; self.row=None; self.cell=None

    def handle_starttag(self,tag,attrs):
        if tag=="tr":self.row=[]
        if tag in ("th","td"):self.cell=[]
    def handle_data(self,data):
        if self.cell is not None:self.cell.append(data)
    def handle_endtag(self,tag):
        if tag in ("th","td") and self.cell is not None:self.row.append("".join(self.cell).strip());self.cell=None
        if tag=="tr" and self.row is not None:self.rows.append(self.row);self.row=None


def output(cell):
    return next(z["data"] for z in cell["outputs"] if "text/html" in z.get("data",{}))


def rows(cell):
    t=Table();t.feed("".join(output(cell)["text/html"]));return t.rows


def run(stage):
    p=stage/"refs/source/6C_cellular_proximity_imputation_dgea.ipynb";n=json.loads(p.read_bytes())["cells"]
    dst=stage/"analysis/published";dst.mkdir(exist_ok=True)
    results={}
    for name,table,lists in [("T-cell-near-far",6,7),("T-cell-strong-weak",12,13),("NSC-near-far",18,19),("NSC-strong-weak",26,28)]:
        code="".join(n[lists]["source"]);assert "(df['SpaGE p']<0.05)&(df['Tangram p']<0.05)" in code.replace(" ","") or "(df['SpaGE p']<0.05)&(df['Tangram p']<0.05)" in code
        text="".join(n[lists]["outputs"][0]["text"])
        if lists==19: text += "".join(n[20]["outputs"][0]["text"])
        up,down=text.split("DOWN:");up=up.split("UP:")[1].split();down=down.split()
        assert len(set(up))==len(up) and len(set(down))==len(down) and not set(up)&set(down)
        vals=rows(n[table]);assert vals[0]==["","SpaGE p","Tangram p","SpaGE t","Tangram t"]
        n_total=int(re.search(r"\[(\d+) rows x 4 columns\]","".join(output(n[table])["text/plain"])).group(1))
        n_visible=0;decisions={}
        with (dst/(name+".tsv")).open("w") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerow(vals[0])
            for entry in vals[1:]:
                if entry[0]=="...":continue
                assert len(entry)==5
                gene=entry[0];p1,p2,t1,t2=map(float,entry[1:]);expected="UP" if gene.capitalize() in up else "DOWN" if gene.capitalize() in down else "UNSELECTED"
                inferred="UNSELECTED"
                if p1<.05 and p2<.05:
                    if t1>0 and t2>0:inferred="UP"
                    if t1<0 and t2<0:inferred="DOWN"
                assert inferred==expected,(gene,expected,inferred)
                n_visible+=1;decisions[gene]=expected;writer.writerow(entry)
        assert n_visible==10
        (dst/(name+"-listed.json")).write_text(json.dumps(dict(up=up,down=down)))
        results[name]=dict(source_rows=n_total,up=len(up),down=len(down),both_reported=len(up)+len(down),
                           displayed_numeric_rows=n_visible,displayed_decisions=dict(up=sum(x=="UP" for x in decisions.values()),down=sum(x=="DOWN" for x in decisions.values())),
                           numeric_source="Pandas truncated head and tail, output sorted by SpaGE P. Membership checked against the complete printed lists.")
    q=stage/"refs/source/6C_cellular_proximity_imputation_signatures.ipynb";s=json.loads(q.read_bytes())["cells"]
    plot={}
    for name,i in [("T-cell-strong-weak",31),("T-cell-near-far",34),("NSC-strong-weak",37),("NSC-near-far",40)]:
        data=rows(s[i]);idx=data[0].index("-log p-value");dr=data[0].index("up_down")
        plot[name]=[dict(id=r[0],label=r[data[0].index("signature")],minus_log10_p=float(r[idx]),direction=r[dr],
                         test="TISSUE SpaGE signature" if r[0].startswith("GO_") else "measured-gene Mann–Whitney") for r in data[1:]]
    def pop(c):
        v=rows(s[c]);return {a:int(b) for a,b in zip(v[1][1:],v[2][1:])}
    result=dict(status="PASS",source_dgea_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                source_signatures_sha256=hashlib.sha256(q.read_bytes()).hexdigest(),reported_deg=results,figure_6_signature_data=plot,
                notebook_NSC_near_cell_counts=pop(27),notebook_NSC_far_cell_counts=pop(28),
                qualification="Original displayed test statistics and complete DEG lists are distinct. Reported manuscript signature P values are from SpaGE/TISSUE or separate measurements as indicated by notebook inputs.")
    (stage/"STUDY-PUBLISHED.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
