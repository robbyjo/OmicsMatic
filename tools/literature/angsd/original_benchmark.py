"""Prepare the real male X interval inputs, measured-read mixture and single/threaded jackknife comparison."""
import argparse
import gzip
import hashlib
import json
import subprocess
from original_compare import PANEL,REGION,ROOT,ROW,bam
from original_reference import sha

def prepare():
    mix=ROOT/"mixture"
    mix.mkdir()
    subset=mix/"GBR-sampled.bam"
    subprocess.run(["samtools","view","--no-PG","-b","-s","7.35","-o",str(subset),str(bam("HG00096"))],check=True)
    subprocess.run(["samtools","merge","--no-PG","-o",str(bam("measured-mix")),str(bam("NA12889")),str(subset)],check=True)
    subprocess.run(["samtools","index",str(bam("measured-mix"))],check=True)
    (ROOT/"direct").mkdir()
    runtime=ROOT/"runtime/0.935"
    for name in ("NA12889","HG00096","measured-mix"):
        d=ROOT/"direct"/name;d.mkdir()
        with (d/"counts.log").open("xb") as f:
            subprocess.run([str(runtime/"angsd"),"-i",str(bam(name)),"-r",REGION,"-doCounts","1","-iCounts","1",
                "-minMapQ","30","-minQ","30","-out","counts"],cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
        cmd=[str(runtime/"misc/contamination"),"-a","counts.icnts.gz","-h",str(PANEL),"-b","20000000","-c","21000000","-s","7","-j","100"]
        with (d/"print.txt").open("xb") as out,(d/"estimate.log").open("xb") as diag:
            subprocess.run(cmd+["-k","1","-p","2"],cwd=d,stdout=out,stderr=diag,check=True)
        for t in (1,2):
            with (d/f"p{t}.stdout").open("xb") as out,(d/f"p{t}.log").open("xb") as diag:
                rc=subprocess.run(cmd+["-p",str(t)],cwd=d,stdout=out,stderr=diag).returncode
            (d/f"p{t}.exit").write_text(str(rc)+"\n")

def report():
    observations={}
    for name in ("NA12889","HG00096","measured-mix"):
        d=ROOT/"direct"/name
        statuses=[int((d/f"p{t}.exit").read_text()) for t in (1,2)]
        one,two=[ROW.findall((d/f"p{t}.log").read_text()) for t in (1,2)]
        assert statuses==[0,0] and len(one)==len(two)==4
        assert all(a[:5]==b[:5] for a,b in zip(one,two))
        with gzip.open(d/"counts.icnts.gz","rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
        observations[name]=dict(alignments=int(subprocess.check_output(["samtools","view","-c",str(bam(name))])),
            bam_sha256=sha(bam(name)),count_vector_sha256=digest,one_thread=one,two_threads=two,
            raw_exit_codes=statuses,seed=7,max_jackknife=100)
    assert abs(float(observations["NA12889"]["one_thread"][0][-1])-float(observations["NA12889"]["two_threads"][0][-1]))>.001
    result=dict(status="PASS",source_revision="fe3546fd4a8cb1f7462799b38b0aac620ca40fe0",interval=REGION,
        input_mapq=30,input_baseq=30,observations=observations,
        conclusion="The historical single-thread ML jackknife uses an incorrect optimizer parameter. Original ML SEs from both thread counts are retained, including near-zero values.")
    with (ROOT/"ORIGINAL-JACKKNIFE.json").open("x") as f:
        json.dump(result,f,indent=2);f.write("\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--prepare",action="store_true")
    if p.parse_args().prepare: prepare()
    report()
