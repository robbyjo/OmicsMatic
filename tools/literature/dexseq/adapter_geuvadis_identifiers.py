"""Verify the author's gene-minimum rule after original DEXSeq sanitizes distinct input labels to one gene."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--jar",required=True,type=Path)
p.add_argument("--work",required=True,type=Path)
p.add_argument("--library",required=True,type=Path)
o=p.parse_args()
w=o.work.resolve()
root=w/"id-collision"
root.mkdir()
def load(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))
def write(path,rows):
    with path.open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=rows[0],delimiter="\t",lineterminator="\n")
        out.writeheader();out.writerows(rows)
observed=load(w/"package-p201/results.tsv")
groups={}
for row in observed:
    if row["padj"]!="NA": groups.setdefault(row["groupID"],[]).append((float(row["padj"]),row["featureID"]))
group=next(g for g,v in sorted(groups.items()) if len(set(x for x,_ in v))>=2 and max(x for x,_ in v)-min(x for x,_ in v)>.01)
vals=groups[group]
expected=min(x for x,_ in vals)
wrong, feature=max(vals)
for name,path in [("counts.tsv",w/"input/counts.tsv"),("fractions.tsv",w/"package-p201/fractions.tsv")]:
    rows=load(path)
    target,=[r for r in rows if r["gene_id"]==group and r["feature_id"]==feature]
    target["gene_id"]=group[0]+" "+group[1:]
    write(root/name,rows)
cmd=["java","-jar",str(o.jar.resolve()),"dexseq","original","--counts",str(root/"counts.tsv"),"--samples",str(w/"input/samples.tsv"),
     "--fractions",str(root/"fractions.tsv"),"--profile","p201","--covariates","log_library_size",
     "--reference","AA","--test","G_carrier","--release","1.58.0","--r-library",str(o.library.resolve()),"--out",str(root/"result")]
pr=subprocess.run(cmd,capture_output=True,text=True)
assert pr.returncode==0,pr.stderr
assert "removed from the identifiers" in pr.stderr,pr.stderr
assert (root/"result/results.tsv").read_bytes()==(w/"package-p201/results.tsv").read_bytes()
usage=load(root/"result/usage.tsv")
rows=[r for r in usage if r["gene_id"].replace(" ","")==group]
assert len(rows)>=2 and len(set(r["gene_id"] for r in rows))==2
assert all(float(r["gene_switch_q_value"])==expected for r in rows)
assert wrong!=expected
with o.jar.open("rb") as f: h=hashlib.file_digest(f,"sha256").hexdigest()
(w/"ADAPTER-IDENTIFIERS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=h,raw_parent_labels=2,
    fitted_gene=group,feature_with_split_raw_label=feature,fitted_features=len(rows),minimum_fitted_gene_padj=expected,
    padj_for_changed_feature=wrong,feature_results_byte_identical=True,all_feature_gene_minima_match=True,
    original_identifier_warning_reported=True),indent=2)+"\n")
