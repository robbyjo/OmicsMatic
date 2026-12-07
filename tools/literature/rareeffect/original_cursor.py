"""Qualify the archived file cursor diagnostic on two PLINK orderings of identical genotypes."""
import argparse,json
from pathlib import Path
from original_direct import table,sha,command,RUNTIME

def reorder(source,target,variant):
    lines=source.with_suffix(".bim").read_bytes().splitlines(keepends=True)
    index=next(i for i,row in enumerate(lines) if row.split()[1].decode()==variant)
    n=len(source.with_suffix(".fam").read_bytes().splitlines());w=(n+3)//4
    data=source.with_suffix(".bed").read_bytes();assert data[:3]==b"\x6c\x1b\x01" and len(data)==3+len(lines)*w
    order=[index]+[i for i in range(len(lines)) if i!=index]
    target.with_suffix(".bim").write_bytes(b"".join(lines[i] for i in order))
    target.with_suffix(".bed").write_bytes(data[:3]+b"".join(data[3+i*w:3+(i+1)*w] for i in order))
    target.with_suffix(".fam").write_bytes(source.with_suffix(".fam").read_bytes())

def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);ap.add_argument("jar",type=Path);a=ap.parse_args();r=a.root.resolve();jar=a.jar.resolve()
    d=r/("cursor-"+sha(jar)[:12]);d.mkdir(exist_ok=True);g=r/"fixtures/THREE.group";t=d/"reordered"
    b=r/"fixtures/orientation";reorder(b,t,"rs21");s=r/"source/SAIGE-main/extdata/output/example_quantitative.rda"
    healthy=r/("packaged-"+sha(jar)[:12])/"three-quantitative-fit/original/result_effect.txt";assert healthy.is_file()
    results=[]
    for profile,prefix,risk in [("late-first",t,True),("unscored-leading",b,False)]:
        anchor=["--gene","THREE","--groups",g,"--bfile",prefix];fit=d/(profile+"-fit");score=d/(profile+"-score")
        for operation,path,extra in [("original",fit,["--chrom","1","--trait","quantitative","--mac-threshold","1","--null-model",s]),("original-score",score,["--effects",healthy])]:
            if not path.exists():command(["java","-jar",jar,"rareeffect",operation,*anchor,*extra,"--out",path],d/(path.name+".log"))
            message=(path/"WARNINGS.md").read_text() if (path/"WARNINGS.md").exists() else ""
            token="incorrect BED genotype for first BIM marker rs21";assert (token in message)==risk
            if risk:assert "real unscored leading marker" in message and ("class and total PRS" if operation.endswith("score") else "variant effects, uncertainty and gene variance estimates") in message
            results.append(dict(order=profile,operation=operation,marker_specific_warning=token in message))
    f=lambda case:table(d/(case+"-score")/"original/result_THREE_score.txt")
    first=f("late-first");second=f("unscored-leading");assert [x["IID"] for x in first]==[x["IID"] for x in second]
    differences=sum(float(x["PRS"])!=float(y["PRS"]) for x,y in zip(first,second));assert differences>0
    e=lambda case:{x["MarkerID"]:x for x in table(d/(case+"-fit")/"original/result_effect.txt")}
    a,b=e("late-first"),e("unscored-leading")
    altered=sum(a.get(k)!=b.get(k) for k in a.keys()|b.keys());assert altered>0
    receipt=dict(status="PASS",jar_sha256=sha(jar),source="src/PLINK.cpp conditional seek for zero-based index 0 in read_matrix_by_one_marker",source_group="THREE, controlled annotations of original example genotypes",allele_order_and_variant_identities_preserved=True,participants=len(first),affected_scores=differences,affected_effect_rows=altered,controls=results)
    (r/"ORIGINAL-CURSOR.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":main()
