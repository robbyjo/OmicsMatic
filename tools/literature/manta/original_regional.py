"""Make a documented intrachromosomal HCC1954 sensitivity using whole measured records.
Leave raw input intact. The legacy caller cannot resolve SA chromosomes omitted from
the chr21 dictionary of this regional panel. Keep the observed original diagnostic.
"""
from collections import Counter
import json
import os
from pathlib import Path
import subprocess as sp
import sys
from original_setup import sha

def source_diagnostic(r):
    h=r/"human";out=r/"direct/linked-paired"
    task=out/"workspace/pyflow.data/logs/pyflow_tasks_stderr_log.txt"
    if not task.exists():
        rt=Path.home()/".local/opt/omicsmatic/manta/1.4.0";py=(rt.parent/"python2.7").resolve()
        env=dict(os.environ,PATH=str(py.parent)+":"+os.environ["PATH"],PYTHONDONTWRITEBYTECODE="1")
        out.parent.mkdir(exist_ok=True)
        with (out.parent/"linked-paired.configure.log").open("w") as log:
            sp.run([py,rt/"bin/configManta.py","--normalBam",h/"HCC1954N_WGS_210.chr21.bam","--tumorBam",h/"HCC1954T_WGS_210.chr21.bam","--referenceFasta",h/"hg19.chr21.fa","--exome","--candidateBins","4","--callRegions",h/"windows.bed.gz","--runDir",out],stdout=log,stderr=sp.STDOUT,env=env,check=True)
        with (out.parent/"linked-paired.workflow.log").open("w") as log:
            status=sp.run([py,out/"runWorkflow.py","-m","local","-j","1","-g","4"],stdout=log,stderr=sp.STDOUT,env=env)
            assert status.returncode!=0
    return task

def main():
    r=Path(sys.argv[1]).resolve();h=r/"human";samples=[]
    for label in ["T","N"]:
        source=h/("HCC1954"+label+"_WGS_210.chr21.bam");out=h/("HCC1954"+label+".contained.bam")
        inp=sp.Popen(["samtools","view","--no-PG","-h",source],stdout=sp.PIPE,text=True)
        wr=sp.Popen(["samtools","view","--no-PG","-b","-o",out,"-"],stdin=sp.PIPE,text=True)
        kept=omitted=0;refs=Counter()
        for line in inp.stdout:
            if not line.startswith("@"):
                f=line.rstrip("\n").split("\t")
                chroms={part.split(",",1)[0] for sa in f[11:] if sa.startswith("SA:Z:") for part in sa[5:].split(";") if part}
                external=chroms-{"chr21"}
                if external:
                    omitted+=1;refs.update(external);continue
                kept+=1
            wr.stdin.write(line)
        inp.stdout.close();wr.stdin.close();assert inp.wait()==wr.wait()==0
        sp.run(["samtools","index",out],check=True)
        assert kept>100000 and omitted>0
        samples.append(dict(sample="HCC1954"+label,retained_alignments=kept,excluded_alignments_with_external_SA=omitted,external_contigs=len(refs),original_bam_sha256=sha(source),contained_bam_sha256=sha(out)))
    task=source_diagnostic(r)
    diag=[l.split("std::exception::what:")[-1].strip() for l in task.read_text().splitlines() if "std::exception::what: Split alignment segment maps to an unknown chromosome:" in l]
    assert diag
    (r/"ORIGINAL-REGIONAL.json").write_text(json.dumps(dict(status="PASS",original_region_only_diagnostic=diag[0],scope="Separate sensitivity excludes entire alignment records with an SA target outside the single chromosome. Original inputs and warning are preserved. Human chr21 windows, same-chromosome mates and coordinates follow the DELLY input recovery record.",samples=samples),indent=2)+"\n")
if __name__=="__main__":main()
