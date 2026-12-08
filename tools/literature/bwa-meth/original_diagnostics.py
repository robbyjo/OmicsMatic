"""Check release classification of missing tools, unsupported versions and altered original indexes."""
import json,shutil,subprocess,sys
from pathlib import Path
from original_install import sha
from original_direct import PREFIX,ENV
def main(work,jar):
    test=work/"release-diagnostics";test.mkdir();idx=work/"packaged/index-locus"
    broken=test/"missing-interpreter";broken.write_text("#!/definitely-unavailable-omicsmatic-bwameth/python\n");broken.chmod(0o700)
    version=test/"other-release";version.write_text("#!/bin/sh\necho 'bwa-meth.py 0.2.9'\n");version.chmod(0o700)
    damaged=test/"changed-index";shutil.copytree(idx,damaged)
    with (damaged/"reference.fa.bwameth.c2t.ann").open("ab") as f:f.write(b"\n")
    cases={"missing-interpreter":(idx,broken,3),"missing-executable":(idx,test/"absent",3),
           "wrong-release":(idx,version,3),"modified-index":(damaged,PREFIX/"bwameth.py",2)}
    out={}
    for name,(index,exe,expected) in cases.items():
        dest=test/("out-"+name);cmd=["java","-jar",str(jar),"bwa-meth","align","--index",str(index),"--read1",str(work/"human/locus/gm12878-GEM.fastq.gz"),"--bwameth",str(exe),"--out",str(dest)]
        proc=subprocess.run(cmd,env=ENV,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (test/(name+".log")).write_text(proc.stdout)
        assert proc.returncode==expected,(name,proc.returncode,proc.stdout)
        warn=(dest/"WARNINGS.md").read_text();label="SKIP3." if expected==3 else "FAIL2."
        assert label in warn and label in proc.stdout and not (dest/"alignment.sam").exists() and not (dest/"alignment.bam").exists()
        out[name]={"exit_code":expected,"warning_in_console_and_file":True,"actionable_warning_class":label,"no_alignment_files":True}
    (work/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps({"status":"PASS","jar_sha256":sha(jar),"cases":out},indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
