"""Qualify the packaged VEST4 commands on released P103/P174 scientific data."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bayesdel"))
from study_package import group_comparison,read

def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()

def qualify(root,jar,sha,work_name="qualified",receipt_name="BENCHMARK-COMPARISON.json"):
    assert digest(jar)==sha
    work=root/work_name;work.mkdir(exist_ok=False)
    def execute(name,op,file,*args):
        dest=work/name
        subprocess.run(["java","-jar",str(jar),"vest4",op,"--input",str(file),*args,"--out",str(dest)],check=True)
        return dest
    ranks=json.loads((root/"STUDY-P103-RANK.json").read_bytes())["profiles"];outputs={}
    ranks["unanimous_reference"]=json.loads((root/"STUDY-RECOVERY-SENSITIVITY.json").read_bytes())["sensitivity"]
    for name,expected in ranks.items():
        file=root/"P103"/("benchmark-"+name+".tsv")
        dest=execute(name,"benchmark",file,"--unit","unit","--label","label","--score","score","--max-positives","2982")
        result=group_comparison(read(file),dest,expected)
        metrics=read(dest/"metrics.tsv").iloc[0];adjusted=metrics.capped_precision_average_precision
        error=abs(adjusted-expected["paper_capped_precision_AP"]);assert error<1e-12
        result.update(capped_precision_average_precision=adjusted,capped_precision_AP_error=error,published_S1=expected.get("published"),difference_from_paper=adjusted-expected["published"] if "published" in expected else None)
        outputs[name]=result
    dest=execute("odds","severity-odds",root/"P103/S4-counts.tsv")
    scientific=json.loads((root/"STUDY-P103-SEVERITY.json").read_bytes())["endpoints"]
    t=read(dest/"odds.tsv");model=t[t.model.str.lower()=="vest4"];odds_errors=[]
    for v in model.itertuples():
        assert all(getattr(v,k)==scientific[v.phenotype]["VEST4_2x2"][k] for k in "abcd")
        odds_errors.append(abs(v.odds_ratio-scientific[v.phenotype]["VEST4_OR"]))
    tab=read(root/"P103/S4-VEST4-pairs.tsv");all_pairs=read(dest/"pairwise.tsv")
    merged=all_pairs.merge(tab,left_on=["phenotype","model1","model2"],right_on=["phenotype","model","other"],validate="one_to_one")
    assert len(model)==2 and len(merged)==74
    p_error=(merged.published_form_p-merged.published).abs().max();upper_error=(merged.upper_tail_p-merged.stable_p).abs().max()
    assert max(odds_errors+[p_error,upper_error])<1e-12
    file=root/"P174/VEST4-score-evidence.tsv";dest=execute("P174","evidence",file,"--id","row","--score","score")
    orig=read(file);result=read(dest/"evidence.tsv")
    assert len(result)==len(orig)==11 and result.id.tolist()==list(range(1,12))
    assert set(result.scheme)=={"pejaver-2022"} and result.category.tolist()==orig.raw_category.tolist()
    assert result.score.tolist()==orig.displayed.tolist() and result.score.tolist()==orig.score.tolist()
    dirs=["red" if c.startswith("PP3") else "green" if c.startswith("BP4") else "yellow" for c in result.category]
    assert dirs==orig.printed_color.tolist()
    report=dict(status="PASS",jar_sha256=sha,subject_rankings=outputs,total_score_tie_blocks_checked=sum(x["tie_blocks"] for x in outputs.values()),
        VEST4_severity=dict(phenotypes=len(model),published_pairwise_cells=len(tab),max_absolute_OR_error=max(odds_errors),max_absolute_published_P_error=p_error,
        max_absolute_stable_P_error=upper_error,published_zero_positive_stable=int(((merged.published==0)&(merged.upper_tail_p>0)).sum())),
        P174_evidence=dict(raw_scores_equal_published=11,directions_equal_PDF_fill=11,calibrated_categories_equal=11,transcripts=int(orig.transcript.nunique())),
        interpretation="The S1 all-case result matches on the capped positive count and boundary precision. The diagnosed-case result is unresolved.")
    (root/receipt_name).write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256")
    a=p.parse_args();qualify(a.root,a.jar,a.sha256)
