"""Compare packaged BridgePRS paper-weight scores with independently computed original phased-VCF values."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("work","jar","oracle","out","inventory"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--java",default="java")
    args=p.parse_args()
    work=args.work.resolve()
    models=json.loads(args.inventory.read_bytes())
    by_model={m["model"]:m for m in models["inventory"]}
    summaries={}
    for label,manifest in [("strict","models.tsv"),("full","full-models.tsv")]:
        root=work/("packaged-"+label)
        subprocess.run([args.java,"-Xmx3g","-jar",str(args.jar.resolve()),"bridgeprs","score-weights",
                        "--bfile",str(work/"phase3"),"--models",str(work/manifest),"--out",str(root)],check=True)
        with (root/"model-coverage.tsv").open() as f:
            covered=list(csv.DictReader(f,delimiter="\t"))
        assert len(covered)==51
        for row in covered:
            m=by_model[row["model"]]
            assert int(row["used"])==m['selected_chr22']
            expected=m['rows'] if label=="full" else m['selected_chr22']
            assert int(row["weights"])==expected
            assert int(row["effect_allele_mismatch"])==(m.get("unmatched_allele_pair",0) if label=="full" else 0)
        sizes,counts,exact,maximum=0,{}, {}, {}
        with gzip.open(args.oracle,"rt") as expect, (root/"scores.tsv").open() as got:
            raw=csv.DictReader(expect,delimiter="\t")
            actual=csv.DictReader(got,delimiter="\t")
            assert raw.fieldnames==actual.fieldnames
            for a,b in itertools.zip_longest(raw,actual):
                assert a is not None and b is not None
                assert all(a[k]==b[k] for k in ('FID','IID','model'))
                for k in ('ALLELE_CT','DENOM','NAMED_ALLELE_DOSAGE_SUM','SCORE1_AVG','SCORE1_SUM','profile_score'):
                    x,y=float(a[k]),float(b[k])
                    if k in ('ALLELE_CT','DENOM','NAMED_ALLELE_DOSAGE_SUM'):
                        assert x==y
                    else:
                        assert math.isclose(x,y,rel_tol=2e-12,abs_tol=2e-13), (a["model"],k,x,y)
                    counts[k]=counts.get(k,0)+1
                    exact[k]=exact.get(k,0)+(x==y)
                    maximum[k]=max(maximum.get(k,0),abs(x-y))
                sizes+=1
        assert sizes==2504*51
        summaries[label]=dict(scores=sizes,checked_fields=counts,binary64_identical=exact,
                              max_absolute_differences=maximum,products={f.name:sha(f) for f in root.iterdir() if f.is_file()})
    if summaries["full"]["products"]["scores.tsv"] != summaries["strict"]["products"]["scores.tsv"]:
        raise ValueError("Complete deposited and strict-aligned panel scores differ")
    result=dict(status="PASS",jar_sha256=sha(args.jar),input_scope="All 51 full author weight files and all 51 strictly aligned chr22 subsets",
                comparison_reference="Phased VCF oracle and the restored PLINK2 comparisons in STUDY-SCORES.json",
                per_input_panel=summaries,full_and_strict_score_files_identical=True)
    args.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
