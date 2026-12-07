"""Exercise recoverable failures, unsupported version options and original LD defaults through the packaged CLI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","data","sumstats","ld","r-base","work","out"):
        ap.add_argument("--"+k,required=True,type=Path)
    ap.add_argument("--jar-sha",required=True)
    ap.add_argument("--java",default="java")
    o=ap.parse_args()
    assert digest(o.jar)==o.jar_sha
    o.work.mkdir(parents=True,exist_ok=False)
    r={"rscript":"/usr/bin/Rscript","r-library":o.r_base/"0.1.1.2/library","release":"0.1.1.2","seed":204}
    ss={**r,"input":o.sumstats,"ld":o.ld}
    genotype={**r,"annotations":o.data/"annotations.tsv","genotypes":o.data/"genotypes.tsv","phenotypes":o.data/"phenotypes.tsv","covariates":o.data/"covariates.tsv"}
    invalid=o.work/"invalid.tsv"
    invalid.write_text("id\tanno\tbeta\tse\na\t1\t0.1\t0\n")
    mismatched=o.work/"mismatch.tsv"
    mismatched.write_text("id\tpheno\nwrong\t0.1\n")
    bad_ld=o.work/"wrong-LD.tsv"
    bad_ld.write_text("id\twrong\nwrong\t1\n")
    missing=o.work/"unavailable"
    cases=[
        ("no-input","original-summary",3,"SKIP3",{**ss,"input":missing}),
        ("no-R","original-summary",3,"Rscript",{**ss,"rscript":missing}),
        ("no-library","original-summary",3,"R library",{**ss,"r-library":missing}),
        ("no-LD-file","original-summary",3,"SKIP3",{**ss,"ld":missing}),
        ("release-mismatch","original-summary",3,"Found AllelicSeries",{**ss,"release":"0.1.1.5"}),
        ("historical-intercept","original-sumstats",3,"no add_intercept",{**genotype,"add-intercept":"true"}),
        ("wrong-LD-IDs","original-summary",2,"identifiers disagree",{**ss,"ld":bad_ld}),
        ("zero-SE","original-summary",2,"positive",{**r,"input":invalid}),
        ("wrong-covariates","original-genotype",2,"identifiers disagree",{**genotype,"phenotypes":mismatched}),
        ("binary-value","original-genotype",2,"both 0 and 1",{**genotype,"binary":"true"}),
        ("no-reportable-source","original-genotype",2,"No non-zero variant classes",{**genotype,"min-mac":"100000"}),
        ("missing-LD-assumption","original-summary",0,"identity",{**r,"input":o.sumstats}),
        ("original-omni","original-genotype",0,"no variants",{**genotype,"omni-only":"true"})
    ]
    def execute(record):
        name,mode,code,marker,opts=record
        dst=o.work/name
        cmd=[o.java,"-jar",str(o.jar),"allelic-series",mode,"--out",str(dst)]
        for k,v in opts.items():cmd.extend(["--"+k,str(v)])
        proc=subprocess.run(cmd,capture_output=True,text=True,timeout=600)
        assert proc.returncode==code and marker.lower() in proc.stderr.lower(),(name,proc.returncode,proc.stderr)
        status=json.loads((dst/"analysis-status.json").read_bytes())
        assert status["exit_code"]==code and marker.lower() in (dst/"WARNINGS.md").read_text().lower()
        if code:
            assert not any((dst/file).exists() for file in ("pvalues.tsv","betas.tsv","sumstats.tsv","ld.tsv","original"))
        else:
            assert (dst/"pvalues.tsv").stat().st_size and (dst/"original/fit.rds").stat().st_size
        answer=dict(exit_code=code,status=status["status"],stderr_and_warning_visible=True)
        if name=="original-omni":
            assert not (dst/"betas.tsv").exists() and len((dst/"pvalues.tsv").read_text().splitlines())==2
            h=digest(dst/"manifest.yaml")
            again=subprocess.run(cmd,capture_output=True,text=True,timeout=600)
            assert again.returncode==2 and digest(dst/"manifest.yaml")==h and "already exists" in again.stderr
            answer["existing_output_preserved"]=True
        return name,answer
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=dict(pool.map(execute,cases))
    o.out.write_text(json.dumps(dict(status="PASS",jar_sha256=o.jar_sha,cases=results),indent=2,sort_keys=True)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
