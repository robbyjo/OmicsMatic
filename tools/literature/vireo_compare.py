"""Compare packaged Vireo with independent v0.5.8 commands on its example and a labeled pool."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from itertools import combinations, permutations
import json
import os
from pathlib import Path
import subprocess


def planted(root):
    donors = ["A", "B", "C"]
    cells = [(f"{d}-{i}", (j,), d) for j, d in enumerate(donors) for i in range(8)]
    cells.extend([("pair-AB", (0, 1), "doublet"), ("pair-BC", (1, 2), "doublet"),
                  ("pair-AC", (0, 2), "doublet"), ("sparse", (), "unassigned")])
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
    cell_file, donor_file = root / "cells.vcf", root / "reference.vcf"
    with cell_file.open("w") as c, donor_file.open("w") as d:
        for stream, names in [(c,[s[0] for s in cells]),(d,donors)]:
            stream.write("##fileformat=VCFv4.2\n"+header+"\t".join(names)+"\n")
        for i in range(135):
            # All 27 possible diploid genotype triples repeat five times.
            geno = [i % 3, (i // 3) % 3, (i // 9) % 3]
            prefix = f"1\t{1000+i*500}\trs{i}\tA\tG\t.\tPASS\t.\t"
            genotypes = [("0/0","0/1","1/1")[g]+":"+",".join("0.998" if j==g else "0.001" for j in range(3)) for g in geno]
            d.write(prefix+"GT:GP\t"+"\t".join(genotypes)+"\n")
            calls = [str(12*sum(geno[k] for k in grp)//len(grp))+":24" if grp else "0:0" for _,grp,_ in cells]
            c.write(prefix+"AD:DP\t"+"\t".join(calls)+"\n")
    return cell_file, donor_file, {k:label for k,_,label in cells}


def table(file):
    opener = gzip.open if file.suffix==".gz" else open
    with opener(file, "rt") as f:
        return list(csv.reader(f, delimiter="\t"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("jar",type=Path);p.add_argument("python",type=Path)
    p.add_argument("data",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args(); jar=a.jar.resolve(); python=str(a.python.absolute())
    upstream=str(a.python.parent/"vireo"); data=a.data.resolve(); out=a.out.resolve();out.mkdir()
    base=["java","-jar",str(jar),"vireo"]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MPLCONFIGDIR=str(out/"mpl"))
    report=dict(cases={},controls={})
    def run(cmd,log,code=0):
        with log.open("w") as f:
            result=subprocess.run(list(map(str,cmd)),cwd=out,env=env,stdout=f,stderr=subprocess.STDOUT)
        if result.returncode!=code:
            raise RuntimeError(f"{log}: expected {code}, got {result.returncode}: "+log.read_text()[-700:])

    def compare(name,packed_args,direct_args,truth=None):
        package=out/("package-"+name); direct=out/("direct-"+name)
        run([*base,"--method","assign","--python",python,"--out",package,*packed_args],out/(name+".package.log"))
        run([upstream,"--randSeed","19","--noPlot","-o",direct.name,*direct_args],out/(name+".direct.log"))
        results=package/"results"; compared={}
        for n in ["donor_ids.tsv","summary.tsv","prob_singlet.tsv.gz","prob_doublet.tsv.gz"]:
            rows=table(results/n); assert rows==table(direct/n),(name,n)
            compared[n]=dict(rows=len(rows)-1,header_columns=len(rows[0]),
                             data_column_counts=sorted({len(r) for r in rows[1:]}))
        genotypes="GT_donors.vireo.vcf.gz"
        assert (results/genotypes).exists()==(direct/genotypes).exists()==(name in {"unknown","partial-reference","reference-as-prior"})
        if (direct/genotypes).exists():
            a_rows=[r for r in table(results/genotypes) if not r[0].startswith("##")]
            b_rows=[r for r in table(direct/genotypes) if not r[0].startswith("##")]
            assert a_rows==b_rows,(name,genotypes)
            compared[genotypes]=dict(variants=len(a_rows)-1,donors=len(a_rows[0])-9)
        calls=table(results/"donor_ids.tsv")[1:]
        labels={r[0]:r[1] for r in calls}
        assert len(labels)==len(calls) and (truth is None or labels==truth),(name,Counter(labels.values()),{k:(v,labels.get(k)) for k,v in (truth or {}).items() if labels.get(k)!=v})
        expected=[["cell","donor_id"]]+[[r[0],r[1]] for r in calls if r[1] not in {"doublet","unassigned"}]
        assert table(results/"singlets.tsv")==expected
        donors=table(direct/"prob_singlet.tsv.gz")[0][1:]
        raw=table(direct/"prob_doublet.tsv.gz")
        ordered=[",".join(pair) for pair in permutations(donors,2)]
        model=[",".join(pair) for pair in combinations(donors,2)]
        assert raw[0]==["cell",*ordered]
        assert table(results/"model-pair-probabilities.tsv.gz")==[["cell",*model],*raw[1:]]
        best=table(results/"model-best-pair.tsv")[1:]
        for r,annotated in zip(calls,best,strict=True):
            assert annotated==[r[0],r[1],r[6],model[ordered.index(r[6])]]
        if truth:
            expected_pairs={"pair-AB":"A,B","pair-BC":"B,C","pair-AC":"A,C"}
            assert {r[0]:r[3] for r in best if r[1]=="doublet"}==expected_pairs
        changed=sum(r[2]!=r[3] for r in best if r[1]=="doublet")
        assert "ordered pair labels" in (package/"WARNINGS.md").read_text()
        report["cases"][name]=dict(cells=len(labels),labels=dict(Counter(labels.values())),compared=compared,
                                    exact_upstream_tables=True,exact_selected_singlets=True,known_truth_checked=truth is not None,
                                    model_pair_values_preserved=True,called_doublets_with_different_pair_label=changed)
        return results
    matrix=data/"cellSNP_mat";vcf=data/"cells.cellSNP.vcf.gz"; donors=data/"donors.cellSNP.vcf.gz"; two=data/"donors.two.cellSNP.vcf.gz"
    known=compare("reference-matrix",["--cells",matrix,"--donors",donors],["-c",matrix,"-d",donors])
    second=compare("reference-vcf",["--cells",vcf,"--donors",donors],["-c",vcf,"-d",donors])
    # Record agreement between the authors' two distinct encodings; their inputs can differ.
    maps=[{r[0]:r[1] for r in table(d/"donor_ids.tsv")[1:]} for d in (known,second)]
    common=set(maps[0])&set(maps[1]);report["controls"]["public_cross_encoding"]=dict(common_cells=len(common),same_calls=sum(maps[0][c]==maps[1][c] for c in common))
    for name,ref,n,learn in [("unknown",None,4,False),("partial-reference",two,4,False),
                             ("reference-as-prior",donors,4,True),("subset-reference",donors,3,False)]:
        packed=["--cells",vcf,"--n-donors",n,"--initializations","4"]
        direct=["-c",vcf,"-N",n,"-M","4"]
        if ref:packed.extend(["--donors",ref]);direct.extend(["-d",ref])
        if learn:packed.extend(["--learn-genotypes","true"]);direct.append("--forceLearnGT")
        compare(name,packed,direct)
    c,d,truth=planted(out)
    for tag in ("GT","GP"):
        compare("planted-"+tag,["--cells",c,"--donors",d,"--geno-tag",tag],["-c",c,"-d",d,"-t",tag],truth)
    other=out/"unmatched.vcf";other.write_text(d.read_text().replace("\n1\t","\n2\t"))
    failed=out/"failed"
    run([*base,"--method","assign","--cells",c,"--donors",other,"--geno-tag","GT","--python",python,"--out",failed],out/"failed.log",2)
    skipped=out/"skipped"
    run([*base,"--method","assign","--python",out/"missing-python","--out",skipped],out/"skipped.log",3)
    for folder in (failed,skipped):
        assert not (folder/"results").exists() and (folder/"WARNINGS.md").is_file()
    report["controls"]["no_shared_sites_and_missing_runtime"]=[2,3]
    report["jar_sha256"]=hashlib.sha256(jar.read_bytes()).hexdigest()
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()
