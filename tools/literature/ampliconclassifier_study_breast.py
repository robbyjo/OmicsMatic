"""Check the public breast-cancer breakpoint example against the three reported 5-Mb windows."""
import argparse
import csv
import hashlib
import json
import subprocess
import urllib.request
from pathlib import Path


def check(stage,jar):
    base="https://raw.githubusercontent.com/RyulKim-Inocras/breast_cancer/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/"
    sources={"P042-edges.tsv":("Example_data/df_ecdna.tsv","874c5a78fffc0eb2a7418029cc280550252e484ec27d41820f88ae401dca164d"),
             "P042-source.R":("Figure_4/focal_amplifications.R","41ef986ddafe1a08ec99745cf88705f8903b18ff18a8ef9f4414b0a5bb1b31f4")}
    for n,(relative,expected) in sources.items():
        data=urllib.request.urlopen(base+relative,timeout=40).read()
        assert hashlib.sha256(data).hexdigest()==expected
        (stage/"refs"/n).write_bytes(data)
    edges=stage/"refs/P042-edges.tsv"
    tile=stage/"inputs/P042-tiles.tsv"
    tile.write_text("chr\tstart\tend\nchr8\t35000000\t40000000\nchr11\t65000000\t70000000\nchr17\t35000000\t40000000\n")
    sect=(stage/"refs/P042-source.R").read_text().splitlines()
    assert "amplicon_classification_profiles.tsv" in sect[36] and 'ecdna=\x60ecDNA+\x60' in sect[51] and 'ecdna=="Positive"' in sect[54]
    dest=stage/"package"/hashlib.file_digest(jar.open("rb"),"sha256").hexdigest()/"P042"
    subprocess.run(["java","-jar",jar,"ampliconarchitect","endpoint-bins","--edges",edges,"--tiles",tile,"--out",dest],cwd=stage,check=True)
    oracle="""a=commandArgs(TRUE); e=read.delim(a[1]); t=read.delim(a[2])
    for(i in seq_len(nrow(t))) {z=t[i,]; ids1=unique(e$tumor_id[e$chrom1==z$chr & e$pos1>=z$start & e$pos1<z$end])
      ids2=unique(e$tumor_id[e$chrom2==z$chr & e$pos2>=z$start & e$pos2<z$end])
      cat(length(ids1),length(ids2),length(union(ids1,ids2)),"\\n")}"""
    ref=[list(map(int,l.split())) for l in subprocess.check_output(["Rscript","--vanilla","-e",oracle,edges,tile],text=True).splitlines()]
    with (dest/"endpoint-bins.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    for r,(n1,n2,union) in zip(rows,ref,strict=True):
        assert tuple(int(r[k]) for k in ("n1","n2","n"))==(n1,n2,n1+n2)
        r["distinct_tumors_with_either_end"]=union
    with edges.open() as f:
        data=list(csv.DictReader(f,delimiter="\t"))
    result=dict(example_edges=len(data),example_tumors=len({e["tumor_id"] for e in data}),
                hotspot_windows=rows,source_script_commit="ff4d27a3d5f78dae7ffa6587943a315dce12d6fe",
                source_script_sha256=sources["P042-source.R"][1],release_version_reported_for_classifier=None,
                original_cohort_positive=387,original_cohort_total=1364,complete_classification_ledger_available=False)
    (dest/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",type=Path,required=True)
    parser.add_argument("--jar",type=Path,required=True)
    a=parser.parse_args()
    check(a.stage,a.jar)
