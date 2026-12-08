"""Exercise actual packaged recovery behavior, genuine BAM/CRAM equivalence and source-empty channels."""
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
from original_setup import EXE,save,sha

def main(r,jar,digest):
    assert sha(jar)==digest
    root=r/"diagnostics";root.mkdir(exist_ok=True);src=r/"source/examples/case-control";bam=src/"bamlets/sample1.bam";ref=src/"reference.fasta"
    base={"reads":bam,"reference":ref,"executable":EXE};manifest=root/"samples.tsv";profile=r/"direct/case-control_sample1/sample.str_profile.json"
    manifest.write_text(f"one\tcase\t{profile}\n")
    m={"manifest":manifest,"reference":ref,"executable":EXE}
    noindex=root/"noindex.fa";shutil.copyfile(ref,noindex)
    def stub(label,body):
        p=root/(label+".sh");p.write_text('#!/bin/sh\nif [ "$1" = "--version" ]; then echo "ExpansionHunter Denovo v0.9.0"; exit 0; fi\n'+body+'\n');p.chmod(0o700);return p
    result=[]
    def check(name,op,options,code,needle):
        dest=root/name
        if not dest.exists():
            cmd=["java","-jar",str(jar),"expansionhunter-denovo",op,"--out",str(dest)]
            for k,v in options.items():cmd+=["--"+k,str(v)]
            out=sp.run(cmd,capture_output=True,text=True)
            assert out.returncode==code,(name,out.returncode,out.stderr)
        status=json.loads((dest/"analysis-status.json").read_text());warnings=(dest/"WARNINGS.md").read_text() if (dest/"WARNINGS.md").exists() else ""
        assert status["exit_code"]==code and needle.lower() in warnings.lower(),(name,warnings)
        if code:
            assert not (dest/"original").exists() and not (dest/"summary.tsv").exists()
            assert f"{'FAIL' if code==2 else 'SKIP'}{code}." in warnings
        result.append(dict(case=name,code=code,contains=needle,scientific_outputs_admitted=(code==0)))
        return dest
    check("absent-runtime","original-profile",dict(base,executable=root/"absent-executable"),3,"install ExpansionHunterDenovo")
    check("wrong-version","original-profile",dict(base,executable="/bin/echo"),3,"Select the original")
    check("absent-input","original-profile",dict(base,reads=root/"absent.bam"),3,"--reads")
    check("remote-input-requires-local-copy","original-profile",dict(base,reads="https://example.invalid/missing.bam"),3,"Restore")
    check("invalid-mapq","original-profile",dict(base,**{"max-irr-mapq":"300"}),2,"max-irr-mapq")
    check("invalid-unit-range","original-profile",dict(base,**{"min-unit-len":"20","max-unit-len":"3"}),2,"max-unit-len")
    check("missing-index-merge","original-merge",dict(m,reference=noindex),3,"samtools faidx")
    check("missing-upstream-products","original-profile",dict(base,executable=stub("omits","exit 0")),2,"omitted")
    check("external-failure","original-profile",dict(base,executable=stub("nonzero","echo 'original diagnostic' >&2; exit 7")),2,"exited 7")
    check("external-timeout","original-profile",dict(base,executable=stub("timeout","sleep 16"),**{"timeout-seconds":"1"}),2,"timeout-seconds")
    for name,lines,code,needle in [
        ("duplicate-sample",f"one\tcase\t{profile}\none\tcontrol\t{profile}",2,"Duplicate"),
        ("invalid-status",f"one\tunknown\t{profile}",2,"case|control"),
        ("missing-profile",f"one\tcase\t{root/'missing.json'}",3,"Sample profile")]:
        p=root/(name+".tsv");p.write_text(lines+"\n");check(name,"original-merge",dict(m,manifest=p),code,needle)
    for name,content,needle in [("invalid-depth",{"Depth":0,"ReadLength":150},"Depth must"),("invalid-json",[],"JSON object")]:
        p=root/(name+".json");save(p,content);t=root/(name+".tsv");t.write_text(f"one\tcontrol\t{p}\n");check(name,"original-merge",dict(m,manifest=t),2,needle)
    empty=root/"empty.bam";head=sp.check_output(["samtools","view","-H",bam])
    sp.run(["samtools","view","-b","-o",empty,"-"],input=head,check=True)
    check("empty-primary-records","original-profile",dict(base,reads=empty),2,"cannot estimate its depth")
    different=root/"unshared.fa";different.write_text(">different\nACGT\n");sp.run(["samtools","faidx",different],check=True)
    check("unshared-reference","original-profile",dict(base,reference=different),2,"no shared contig")
    cram=root/"example.cram";sp.run(["samtools","view","--no-PG","-O","CRAM,version=3.0","-T",ref,"-o",cram,bam],check=True)
    check("missing-index-cram","original-profile",dict(base,reference=noindex,reads=cram),3,"samtools faidx")
    output=check("valid-cram","original-profile",dict(base,reads=cram),0,"")
    for ext in ["str_profile.json","locus.tsv","motif.tsv"]:
        assert (output/"original"/("sample."+ext)).read_bytes()==(r/"direct/case-control_sample1"/("sample."+ext)).read_bytes()
    check("bam-without-fasta-index","original-profile",dict(base,reference=noindex),0,"samtools faidx")
    save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=digest,count=len(result),controls=result,cram="CRAM 3.0 encoding of the original release example BAM, source FASTA indexed, zero alignment indices required. All three scientific products matched the direct BAM run.",scope="CLI takes local inputs. Missing HTTP-named input is classified as an unavailable local prerequisite; fetch the alignment independently before use."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
