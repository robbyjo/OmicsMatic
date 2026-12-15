"""Run direct or normal SHAPEIT4 control cases and compare both phase references."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

CASES = [("ASA","4.1.2",4101), ("ASA","4.1.2",4102), ("ASA","4.2.2",4101),
         ("UKB","4.2.2",4101), ("UKB","4.2.2",4102), ("UKB","4.1.2",4101)]


def run(args):
    stage=args.stage.resolve()
    out=stage/("packaged" if args.jar else "direct")
    out.mkdir()
    results={}
    for assay, version, seed in CASES:
        name=f"{assay}-{version}-{seed}"
        dest=out/name
        source=stage/assay/"target.vcf.gz"
        exe=args.runtime_root/version/"bin/shapeit4"
        r="chr22:30000001-31000000"
        if args.jar:
            cmd=["java","-Xmx1g","-jar",str(args.jar.resolve()),"shapeit4","phase-original",
                 "--input",str(source),"--region",r,"--expected-version",version,"--executable",str(exe),
                 "--threads","1","--seed",str(seed),"--out",str(dest),"--no-config","--no-log"]
        else:
            dest.mkdir()
            cmd=[str(exe),"--input",str(source),"--region",r,"--thread","1","--seed",str(seed),
                 "--output",str(dest/"phased.vcf.gz")]
        fit=subprocess.run(cmd,capture_output=True,text=True,cwd=stage)
        (out/(name+".log")).write_text(fit.stdout+fit.stderr)
        if fit.returncode:
            raise ValueError(f"{name}: {fit.stderr[-400:]} {fit.stdout[-400:]}")
        phased=dest/"phased.vcf.gz"
        assert phased.is_file(),list(dest.iterdir())
        fields=subprocess.check_output(["bcftools","query","-f","%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",str(phased)])
        results[name]={"phased_gt_sha256":hashlib.sha256(fields).hexdigest(),
                       "markers":len(fields.splitlines())}
        if args.jar:
            direct=stage/"direct"/name/"phased.vcf.gz"
            check=subprocess.check_output(["bcftools","query","-f","%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",str(direct)])
            assert fields==check
        for test in ("parents","release"):
            truth=stage/assay/(test+".vcf.gz")
            opts=[]
            if args.jar:
                eval_dir=dest/("evaluate-"+test)
                cmd=["java","-Xmx1g","-jar",str(args.jar.resolve()),"shapeit4","evaluate","--estimated",str(phased),
                     "--truth",str(truth),"--out",str(eval_dir),"--no-config","--no-log"]
                subprocess.run(cmd,capture_output=True,text=True,check=True)
                opts=["--summary",str(eval_dir/"summary.tsv")]
            import sys
            result=subprocess.check_output([sys.executable,"-B",str(args.comparator),str(phased),str(truth),*opts],text=True)
            results[name][test]=json.loads(result)
        (out/"results.json").write_text(json.dumps(results,indent=2)+"\n")
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    p.add_argument("runtime_root",type=Path)
    p.add_argument("comparator",type=Path)
    p.add_argument("--jar",type=Path)
    data=run(p.parse_args())
    print(json.dumps({n:{k:v[k]["rate"] for k in ("parents","release")} for n,v in data.items()},indent=2))
