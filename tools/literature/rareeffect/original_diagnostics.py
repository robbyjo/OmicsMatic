"""Exercise the original runner's actionable skips, genuine failures and upstream zero-score admission."""
import argparse,json
from pathlib import Path
from original_direct import command,sha,table

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("jar",type=Path);args=a.parse_args();r=args.root.resolve();jar=args.jar.resolve()
    d=r/("diagnostics-"+sha(jar)[:12]);d.mkdir(exist_ok=True)
    src=r/"source/SAIGE-main/extdata";b=src/"input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly";group=src/"input/group_new_snpid.txt";null=src/"output/example_binary.rda"
    base=["java","-jar",jar,"rareeffect"];totals=[]
    cases=[
        ("missing-gene",3,["original","--gene","NO_SUCH_GROUP","--groups",group,"--null-model",null,"--trait","binary","--chrom","1"]),
        ("missing-null",3,["original","--gene","GENE1","--groups",group,"--null-model",d/"missing.RDA","--trait","binary","--chrom","1"]),
        ("wrong-trait",2,["original","--gene","GENE1","--groups",group,"--null-model",null,"--trait","quantitative","--chrom","1"]),
        ("wrong-chromosome",2,["original","--gene","GENE1","--groups",group,"--null-model",null,"--trait","binary","--chrom","22"]),
        ("wrong-source",3,["original","--gene","GENE1","--groups",group,"--script",group,"--null-model",null,"--trait","binary","--chrom","1"])]
    unknown=d/"unmatched.tsv";unknown.write_text("MarkerID\tBETA\nunknown\t1.5\n")
    cases.append(("unmatched-score",0,["original-score","--gene","GENE1","--groups",group,"--effects",unknown]))
    for label,code,opts in cases:
        out=d/label
        if not out.exists():command([*base,*opts,"--bfile",b,"--out",out],d/(label+".log"),code)
        rec=json.loads((out/"analysis-status.json").read_text())
        assert rec["exit_code"]==code and (out/"WARNINGS.md").is_file()
        if code:assert not (out/"original").exists() and (out/"diagnostics").is_dir()
        else:
            samples=table(out/"original/result_GENE1_score.txt")
            assert len(samples)==1000 and all(float(s["PRS"])==0 for s in samples)
        totals.append(dict(case=label,exit=code,status=rec["status"],prominent_warning=True))
    (r/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=sha(jar),cases=totals),indent=2)+"\n")
if __name__=="__main__":main()
