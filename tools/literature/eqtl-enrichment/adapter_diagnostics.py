"""Check original eQTLEnrichment status codes and recovery instructions through the packaged Java entry."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

from adapter_lcl_inputs import digest


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","panel","source","bin-dir","work","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jar-sha",required=True)
    o=p.parse_args()
    assert digest(o.jar)==o.jar_sha
    o.work.mkdir()
    base={"eqtl":o.panel/"eqtl.chr22.tsv.gz","methods":o.panel/"methods.tsv","predictions":o.panel/"predictions.tsv",
          "source":o.source,"bin-dir":o.bin_dir,"background":o.work/"dry-validation-only.bed"}
    Path(base["background"]).write_text("chr22\t16050000\t16050001\tcontrol\n")
    wrong=o.work/"wrong-method.tsv"
    wrong.write_text("method\tboolean\tinverse_predictor\tthreshold\tscore_col\nunsafe/method\tFALSE\tFALSE\t0.1\tscore\n")
    badmap=o.work/"no-matches.tsv";badmap.write_text("biosample\tGTExTissue\tscE2G_multiome\nGM12878\t\t"+str(o.panel/"gm12878.chr22.tsv.gz")+"\n")
    fake=o.work/"incompatible-installation";(fake/"workflow").mkdir(parents=True)
    (fake/"workflow/Snakefile").write_text("# a different workflow\n")
    missing=o.work/"unavailable"
    cases=[("missing-input",3,"Missing --eqtl",{"eqtl":missing}),
           ("no-python",3,"Cannot launch Python",{"python":missing}),
           ("no-snakemake",3,"Cannot find",{"snakemake":missing}),
           ("no-r-library",3,"Missing --r-library",{"r-library":missing}),
           ("absent-source",3,"Missing --source",{"source":missing}),
           ("wrong-release",3,"Incompatible eQTLEnrichment",{"source":fake}),
           ("invalid-method-name",2,"Method must",{"methods":wrong}),
           ("no-biosample-match",2,"at least one matched tissue",{"predictions":badmap}),
           ("uncompressed-eqtl",2,"gzip-compressed",{"eqtl":base["background"]}),
           ("unordered-distances",2,"strictly increasing",{"distances-kb":"100,10"}),
           ("invalid-cores",2,"cores",{"cores":0})]
    def run(case):
        name,code,match,params=case
        folder=o.work/name
        cmd=["java","-jar",str(o.jar),"eqtl-enrichment","original","--out",str(folder)]
        for k,v in dict(base,**params).items(): cmd+=["--"+k,str(v)]
        res=subprocess.run(cmd,capture_output=True,text=True,timeout=150)
        assert res.returncode==code and match.lower() in res.stderr.lower(),(name,res.returncode,res.stderr)
        assert match.lower() in (folder/"WARNINGS.md").read_text().lower()
        status=json.loads((folder/"analysis-status.json").read_bytes())
        assert code==status["exit_code"] and not (folder/"original/results").exists() and not (folder/"original-summary.json").exists()
        row=dict(exit_code=code,status=status["status"],warning_and_stderr_visible=True,scientific_results_published=False)
        if name=="invalid-cores":
            h=digest(folder/"manifest.yaml")
            again=subprocess.run(cmd,capture_output=True,text=True,timeout=60)
            assert again.returncode==2 and digest(folder/"manifest.yaml")==h and "already exists" in again.stderr
            row["prior_output_preserved"]=True
        return name,row
    with ThreadPoolExecutor(max_workers=3) as pool:
        findings=dict(pool.map(run,cases))
    o.out.write_text(json.dumps(dict(status="PASS",jar_sha256=o.jar_sha,cases=findings),indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
