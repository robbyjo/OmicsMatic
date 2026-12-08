"""Exercise original inputs and missing/invalid controls on the final packaged human pipeline."""
from pathlib import Path
import json
import subprocess
import sys
from original_initial import ROOT,RUNS
from original_resources import sha,save

def main(d,jar):
    from original_profiles import JAR
    assert sha(jar)==JAR
    out=d/"diagnostics";out.mkdir(exist_ok=True)
    parts=d/"test_data/quant";run=RUNS[0];reads=[str(d/"observed"/(run+"_1.fq.gz")),str(d/"observed"/(run+"_2.fq.gz"))]
    fake=out/"invalid.sam";fake.write_text("not a BWA-MEM SAM file\n")
    source_ref=parts/"chr1.fa";errbed=out/"wrong-coordinates.bed";errbed.write_text("chr1\t0\t20\tchr1:0|20\t.\t+\n")
    neg=out/"absent-site.bed";neg.write_text("chr1\t11001\t11600\tchr1:11001|11600\t.\t+\n")
    quant=["--left",reads[0],"--right",reads[1],"--reference-config",str(d/"chr1.yml"),"--prefix","edgecase","--threads","2"]
    detect=["--sam",str(fake),"--reference",str(source_ref)]
    cases=[("missing-ciri2","detect",3,["--ciri2",str(out/"missing.pl")]+detect),("non-sam","detect",2,detect),
           ("invalid-mapq","detect",2,detect+["--min-mapq","99"]),("missing-quantifier","quantify",3,quant+["--ciriquant",str(out/"absent")]),
           ("inconsistent-strand","quantify",2,quant+["--library-type","9"]),("zero-coordinate","quantify",2,quant+["--bed",str(errbed)]),
           ("absent-reference","quantify",3,["--left",reads[0],"--right",reads[1],"--reference-config",str(out/"absent.yml")])]
    results=[]
    for name,mode,expected,opts in cases:
        dst=out/name
        ret=subprocess.run(["java","-jar",str(jar),"ciri",mode+"-original","--out",str(dst)]+opts,capture_output=True,text=True,timeout=300)
        body=json.loads((dst/"analysis-status.json").read_text());assert ret.returncode==expected==body["exit_code"],(name,body)
        assert not (dst/"summary.tsv").exists() and (dst/"WARNINGS.md").is_file()
        results.append(dict(case=name,status=body["status"],exit_code=ret.returncode))
    p=out/"direct-no-overlap";p.mkdir()
    cmd=[str(ROOT/"bin/omicsmatic-ciriquant"),"-1",reads[0],"-2",reads[1],"--config",str(d/"chr1.yml"),"--prefix","edgecase","--bed",str(neg),"--bam",str(d/"direct"/run/"align"/(run+".sorted.bam")),"--no-gene","-o",str(p),"-t","2"]
    with (out/"direct-no-overlap.log").open("w") as f:direct=subprocess.run(cmd,stdout=f,stderr=f,timeout=900).returncode
    pp=out/"packaged-no-overlap";cp=subprocess.run(["java","-jar",str(jar),"ciri","quantify-original","--out",str(pp)]+quant+["--bed",str(neg),"--bam",str(d/"direct"/run/"align"/(run+".sorted.bam")),"--no-gene","true"],capture_output=True,text=True,timeout=900)
    if direct==0:
        assert cp.returncode==0 and (p/"edgecase.gtf").read_bytes()==(pp/"original/edgecase.gtf").read_bytes()
        rows=[line for line in (p/"edgecase.gtf").read_text().splitlines() if not line.startswith("#")];assert not rows and "zero" in (pp/"WARNINGS.md").read_text().lower()
    else:assert cp.returncode==2 and not (pp/"summary.tsv").exists()
    results.append(dict(case="reference-region-with-no-supported-BSJ",original_exit=direct,exit_code=cp.returncode,observed_zero_call_table=direct==0))
    save(d/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),profiles=results))
if __name__=="__main__":main(*[Path(x).resolve() for x in sys.argv[1:]])
