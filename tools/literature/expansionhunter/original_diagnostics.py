"""Exercise the packaged runtime contract, including genuine streaming without an index and natively uncalled variants."""
from pathlib import Path
import json
import os
import subprocess as sp
import sys
from original_setup import CALLER,save,sha
from original_compare import compare

def run(root,jar):
    d=root/"diagnostics";d.mkdir(exist_ok=True);h=root/"human";f=root/"example/input"
    noindex=d/"variants.bam";noindex.symlink_to(f/"variants.bam")
    short=d/"short";short.mkdir();shortbam=short/"variants.bam";shortbam.symlink_to(f/"variants.bam")
    (short/"variants.bai").symlink_to(f/"variants.bam.bai")
    csi=d/"csi";csi.mkdir();indexed=csi/"variants.bam";indexed.symlink_to(f/"variants.bam")
    sp.run(["samtools","index","-c",indexed],check=True)
    nofai=d/"reference.fa";nofai.symlink_to(f/"reference.fa")
    empty=d/"empty.json";save(empty,[])
    malformed=d/"malformed.json";malformed.write_text("[{}")
    invalid=d/"invalid-contig.json";save(invalid,[dict(LocusId="Bad",LocusStructure="(CAG)*",VariantType="Repeat",ReferenceRegion="unknown_contig:1200-1206")])
    slow=d/"timeout-source";slow.write_text("#!/bin/sh\nif [ \"$1\" = --version ]; then echo 'Starting ExpansionHunter v5.0.0'; exit 0; fi\nsleep 30\n")
    slow.chmod(0o700)
    defaults={"reads":f/"variants.bam","catalog":f/"variants.json","reference":f/"reference.fa","sex":"female"}
    cases=[
        ("missing-release",{"executable":d/"absent"},3,"--executable"),
        ("wrong-release",{"executable":"/bin/echo"},3,"v5.0.0"),
        ("missing-fasta-index",{"reference":nofai},3,"samtools faidx"),
        ("missing-seeking-index",{"reads":noindex},3,"samtools index"),
        ("short-index-name",{"reads":shortbam},3,"variants.bam.bai"),
        ("original-csi-seeking",{"reads":indexed},0,None),
        ("streaming-without-index",{"reads":noindex,"analysis-mode":"streaming"},0,None),
        ("empty-catalog",{"catalog":empty},2,"zero loci"),
        ("malformed-catalog",{"catalog":malformed},2,"Malformed"),
        ("invalid-reference-contig",{"catalog":invalid},2,"catalog contig names"),
        ("invalid-ploidy-input",{"sex":"other"},2,"--sex"),
        ("invalid-mode",{"analysis-mode":"unspecified"},2,"--analysis-mode"),
        ("timeout",{"timeout-seconds":"1","executable":slow},2,"timeout-seconds"),
    ]
    rows=[]
    for name,opts,expected,needle in cases:
        target=d/name
        cmd=["java","-jar",jar,"expansionhunter","original-genotype","--out",target]
        for k,v in {**defaults,**opts}.items():cmd+=["--"+k,v]
        p=sp.run(cmd,capture_output=True,text=True)
        assert p.returncode==expected,(name,p.returncode,p.stderr)
        st=json.loads((target/"analysis-status.json").read_text())
        assert st["exit_code"]==expected
        if expected:
            msg=(target/"WARNINGS.md").read_text()
            assert needle in msg and needle in p.stderr and not (target/"original").exists(),(name,msg)
        else:
            # Identical basename to the source demo, whose reference call uses an index.
            compare(root/"direct/release-example",target/"original")
        rows.append(dict(case=name,exit=expected,status=st["status"],output_published=expected==0,actionable=expected!=0))
    direct={}
    for name,reads in [("shortened_bai",shortbam),("appended_csi",indexed)]:
        folder=d/("direct-"+name);folder.mkdir()
        args=[CALLER,"--reads",reads,"--variant-catalog",f/"variants.json","--reference",f/"reference.fa","--output-prefix",folder/"genotypes"]
        p=sp.run(args,capture_output=True);(folder/"caller.log").write_bytes(p.stdout+p.stderr)
        direct[name]=p.returncode
    assert direct=={"shortened_bai":1,"appended_csi":0}
    save(root/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),cases=rows,original_runtime_index_control_exit=direct))
if __name__=="__main__":run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
