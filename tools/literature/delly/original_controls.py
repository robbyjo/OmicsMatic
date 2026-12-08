"""Run additional original controls. The external reference panel is the parent native qualification's public 1000 Genomes panel."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess as sp
from original_benchmark import run,sha

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--panel",type=Path,required=True);a.add_argument("--jar",type=Path,required=True);a.add_argument("--sha",required=True);o=a.parse_args()
    assert sha(o.jar)==o.sha
    r=o.root.resolve();folder=r/"additional";folder.mkdir(exist_ok=True);ref=r/"references/chr21.fa";exe=Path.home()/".local/opt/omicsmatic/delly/0.7.6/bin/delly"
    controls=(o.panel/"normal-panel-samples.txt").read_text().splitlines()[:3]
    bams=[r/"human"/(n+"_WGS_210.chr21.bam") for n in ["HCC1954T","HCC1954N"]]+[o.panel/"panel"/(n+".bam") for n in controls]
    ids=["HCC1954T","HCC1954N",*controls]
    manifest=folder/"multi.tsv";manifest.write_text("sample_id\tbam\n"+"".join(f"{i}\t{b}\n" for i,b in zip(ids,bams)))
    source=r/"human/producer-sites.bcf";vcf=folder/"five-published.vcf"
    sp.run(["bcftools","view","--no-version","-Ov","-o",vcf,source],check=True)
    fitted=folder/"five-direct.bcf"
    run([exe,"call","-t","DEL","-v",source,"-g",ref,"-o",fitted,*bams],folder/"direct.log")
    out=folder/"multi"
    if not out.exists():run(["java","-jar",o.jar,"delly","original-genotype","--bams",manifest,"--reference",ref,"--sites",vcf,"--out",out],folder/"multi.log")
    left=sp.check_output(["bcftools","view","--no-version","-Ov",fitted]);assert left==(out/"original.vcf").read_bytes()
    assert sp.check_output(["bcftools","query","-l",fitted]).decode().splitlines()==ids
    records=sp.check_output(["bcftools","view","-H",fitted]).splitlines();assert len(records)==5
    checks=[]
    def check(label,op,args,status,expected):
        target=folder/label
        if not target.exists():
            res=sp.run(["java","-jar",o.jar,"delly","original-"+op,*map(str,args),"--out",str(target)],capture_output=True,text=True)
            (folder/(label+".log")).write_text(res.stdout+res.stderr)
            assert res.returncode==status,(label,res.stderr)
        msg=(target/"WARNINGS.md").read_text();assert expected.lower() in msg.lower(),(label,msg)
        assert not (target/"original.bcf").exists()
        checks.append(dict(profile=label,exit=status,diagnosis=expected))
    bad=folder/"bad-roles.tsv";bad.write_text("HCC1954T\ttumor\nabsent\tcontrol\n")
    check("unknown-role","filter",["--input",r/"direct/paired-del-indels.bcf","--samples",bad],2,"does not occur")
    check("missing-tool","call",["--executable",folder/"absent"],3,"Install the original DELLY")
    txt=vcf.read_text();badvcf=folder/"wrong-orientation.vcf";badvcf.write_text(txt.replace("CT=3to5","CT=unknown"))
    check("wrong-orientation","genotype",["--reference",ref,"--sites",badvcf,"--bams",manifest],2,"breakpoint orientation")
    absent=folder/"missing-index.fa";absent.write_text(">chr21\nN\n")
    check("missing-faidx","call",["--reference",absent,"--bams",manifest],3,"samtools faidx")
    report=dict(status="PASS",jar_sha256=o.sha,scientific_profile="Five independent real HCC1954 10x deletion sites, matched cell line and three separate 1000 Genomes participants; same hg19 chr21 window data",
        source_input="indexed BCF",packaged_input="plain unindexed VCF of identical sites",sites=len(records),samples=len(ids),normal_panel_controls=len(controls),
        raw_decoded_complete_agreement=True,calls_sha256=hashlib.sha256(b"\n".join(records)).hexdigest(),diagnostics=checks)
    (r/"ORIGINAL-CONTROLS.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
