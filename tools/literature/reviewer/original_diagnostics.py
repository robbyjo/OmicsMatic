"""Qualify normal input recovery, a measured missing-mate sensitivity and terminal error handling."""
from pathlib import Path
import gzip
import json
import os
import subprocess as sp
import sys
from original_compare import args,packaged
from original_inputs import EXE,save,sha

def original_controls(r,base):
    for name,ext in [("short-bai","graph.bai"),("long-csi","graph.bam.csi"),("short-csi","graph.csi")]:
        folder=r/"indices"/name;folder.mkdir(parents=True,exist_ok=True)
        bam=folder/"graph.bam"
        if not bam.exists():bam.symlink_to(base["reads"])
        idx=folder/ext
        if not idx.exists():
            if name=="short-bai":idx.symlink_to(Path(str(base["reads"])+".bai"))
            else:sp.run(["samtools","index","-c","-o",idx,bam],check=True)
        if not (folder/"plot.AR.svg").exists():
            with (folder/"caller.log").open("wb") as log:
                sp.run([EXE,"--reads",bam,"--vcf",base["vcf"],"--catalog",base["catalog"],"--reference",base["reference"],"--locus","AR","--output-prefix",folder/"plot"],stdout=log,stderr=sp.STDOUT,check=True)
    opts=args(r,"HG002-path");opts["region-extension-length"]=1000
    folder=r/"direct/HG002-path";folder.mkdir(parents=True,exist_ok=True)
    if not (folder/"caller.log").exists():
        cmd=[EXE,"--output-prefix",folder/"plot"]
        for k,v in opts.items():cmd.extend(["--"+k,str(v)])
        with (folder/"caller.log").open("wb") as log:assert sp.run(cmd,stdout=log,stderr=sp.STDOUT).returncode!=0
    text=(folder/"caller.log").read_text()
    assert text.count("Encountered inconsistent alignment")==53 and "[error]" in text

def main(r,jar,digest):
    assert sha(jar)==digest
    d=r/"diagnostics";d.mkdir(exist_ok=True)
    base=dict(args(r,"HG002-seeking"),executable=EXE,locus="AR")
    original_controls(r,base)
    done=[]
    def check(name,code,needle="",**changes):
        out=d/name
        if not out.exists():
            res=packaged(jar,out,dict(base,**changes));rc=res.returncode
        else:
            rc=json.loads((out/"analysis-status.json").read_text())["exit_code"]
        assert rc==code,(name,rc,code)
        warnings=(out/"WARNINGS.md").read_text() if (out/"WARNINGS.md").exists() else ""
        assert needle.lower() in warnings.lower(),(name,"expected diagnostic missing")
        if code:assert not (out/"figures.tsv").exists() and not (out/"original").exists()
        else:assert (out/"original/plot.AR.svg").stat().st_size>0
        done.append(dict(control=name,exit_code=rc,checked_diagnostic=needle or "validated complete original figure"))
        return out
    check("no-executable",3,"v0.2.7",executable=d/"absent")
    wrong=d/"wrong-version";wrong.write_text("#!/bin/sh\necho REViewer-v9\n");wrong.chmod(0o700)
    check("wrong-version-rejected",3,"v0.2.7",executable=wrong)
    check("no-bam",3,"--reads",reads=d/"absent.bam")
    for typ,ext,key,warning in [("bam","bam","reads","samtools index"),("fasta","fa","reference","samtools faidx")]:
        path=d/("unindexed."+ext)
        if not path.exists():path.symlink_to(base[key])
        check("no-index-"+typ,3,warning,**{key:path})
    check("absent-locus",2,"missing from",locus="UNKNOWN_LOCUS")
    check("repeated-locus",2,"unique",locus="AR,AR")
    cat=json.loads(base["catalog"].read_text())
    small=next(x["LocusId"] for x in cat if "SmallVariant" in str(x["VariantType"]))
    check("small-variant",2,"repeat-only",locus=small)
    h=base["vcf"].read_text().splitlines()
    check("vcf-without-site",2,"No ExpansionHunter VCF",vcf=write(d/"nosite.vcf",[l for l in h if l.startswith("#") or "VARID=AR;" not in l]))
    lines=[];missing=[];multi=[]
    for line in h:
        f=line.split("\t")
        if not line.startswith("#") and "VARID=AR;" in line:
            keys=f[8].split(":");values=f[9].split(":");i=keys.index("REPCN")
            miss=f.copy();xx=values.copy();xx[i]=".";miss[9]=":".join(xx);missing.append("\t".join(miss))
            j=1 if i!=1 else 2;keys[i],keys[j]=keys[j],keys[i];values[i],values[j]=values[j],values[i]
            f[8]=":".join(keys);f[9]=":".join(values)
            info=f[7].split(";");assert "VARID=AR" in info;info.remove("VARID=AR");f[7]=";".join(x for x in info if x)+";VARID=AR"
        else:missing.append(line)
        lines.append("\t".join(f))
        multi.append(line+("\tadditional_sample" if line.startswith("#CHROM") else "\t"+line.split("\t")[-1] if not line.startswith("#") else ""))
    check("missing-genotype",2,"REPCN",vcf=write(d/"nocall.vcf",missing))
    check("multi-sample",2,"exactly one sample",vcf=write(d/"multi.vcf",multi))
    staged=d/"reordered.vcf.gz"
    with gzip.open(staged,"wt") as f:f.write("\n".join(lines)+"\n")
    adapt=check("staged-parser-fields",0,"placing REPCN third",vcf=staged)
    assert sha(adapt/"original/plot.AR.svg")==sha(r/"direct/HG002-seeking/plot.AR.svg")
    for name in ["long-csi","short-csi","short-bai"]:
        x=check("index-"+name,0,reads=r/"indices"/name/"graph.bam")
        assert sha(x/"original/plot.AR.svg")==sha(r/"indices"/name/"plot.AR.svg")
    check("wrong-graph-extension",2,"region-extension-length",reads=r/"inputs/direct/HG002-path/sorted.bam",vcf=r/"inputs/direct/HG002-path/genotypes.vcf")
    tiny=d/"one-unpaired.bam"
    if not tiny.exists():
        sam=sp.check_output(["samtools","view","--no-PG","-h",base["reads"]]).splitlines()
        i=next(i for i,s in enumerate(sam) if not s.startswith(b"@") and b"XG:Z:AR," in s)
        del sam[i];sp.run(["samtools","view","--no-PG","-b","-o",tiny,"-"],input=b"\n".join(sam)+b"\n",check=True)
        sp.run(["samtools","index",tiny],check=True)
    check("one-unpaired",0,"1 unpaired reads",reads=tiny)
    stub=d/"empty-output";stub.write_text("#!/bin/sh\nif [ \"$1\" = --version ]; then echo 'REViewer v0.2.7'; fi\n");stub.chmod(0o700)
    check("empty-success",2,"omitted",executable=stub)
    hang=d/"timeout-control";hang.write_text("#!/bin/sh\nexec sleep 20\n");hang.chmod(0o700)
    check("timeout",2,"timeout-seconds",executable=hang,**{"timeout-seconds":1})
    save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=digest,controls=done,total=len(done),scope="Controlled user corrections, actual graph data, original accepted BAI/CSI names, and a real removed partner. All nonzero cases withhold incomplete figures. The staged-format and three alternate-index cases reproduce the direct figure byte for byte."))
def write(p,lines):p.write_text("\n".join(lines)+"\n");return p
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
