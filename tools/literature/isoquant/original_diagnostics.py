"""Exercise actionable upstream input, index, annotation and transaction failures."""
import json,os,subprocess,sys
from pathlib import Path
from original_runtime import RUNTIME,save,sha
def main(r,jar):
    d=r/"diagnostics";d.mkdir(exist_ok=True);i=r/"inputs";bare=d/"unindexed.bam"
    if not bare.exists():os.link(i/"mcf7.bam",bare)
    defaults={"reference":str(i/"chr22.fa"),"bam":str(i/"mcf7.bam"),"data-type":"nanopore","threads":"1"}
    cases=[("missing-runtime",dict(isoquant=str(d/"unavailable")),3,"--isoquant"),
           ("missing-reference",dict(reference=str(d/"missing.fa")),3,"--reference"),
           ("no-index",dict(bam=str(bare)),3,"samtools"),
           ("invalid-correction",{"splice-correction":"unknown"},2,"--splice-correction"),
           ("conflicting-input",dict(fastq=str(i/"observed.fastq")),2,"exactly one"),
           ("duplicate-annotation",dict(annotation=str(i/"producer-chr22.gtf")),2,"rejected the annotation")]
    checks=[]
    for name,extra,code,message in cases:
        out=d/name
        cmd=["java","-jar",str(jar),"isoquant","original","--out",str(out)]
        for key,value in (defaults|extra).items():cmd.extend(["--"+key,value])
        result=subprocess.run(cmd,capture_output=True,text=True)
        assert result.returncode==code and message in result.stderr
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==code and not (out/"products.tsv").exists()
        if name in ("no-index","duplicate-annotation"):assert (out/"caller.log").is_file()
        checks.append(dict(control=name,exit_code=code,diagnostic_in_stderr=True,science_table_absent=True))
    save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),checks=checks))
if __name__=="__main__":main(*map(lambda p:Path(p).resolve(),sys.argv[1:]))
