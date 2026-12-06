"""Prepare genuine WARP task inputs and validate that the executable WDL imports match the tagged Broad sources."""
import argparse
import json
import os
from pathlib import Path
import shutil
import zipfile
from original_qualification import REVISIONS


def dump(path, work, values):
    data={work+"."+k:v for k,v in values.items()}
    path.write_text(json.dumps(data,indent=2)+"\n")


def prepare(root, resources, phase):
    work=root/"work"; refs=root/"refs/public"; bio=work/"benchmark"
    intervals=refs/"exome_calling_regions.v1.interval_list"
    panel=bio/"chr20-first2Mb-exome.interval_list"
    if phase=="scientific":
        with intervals.open() as inp,panel.open("w") as dest:
            for line in inp:
                if line.startswith("@"):dest.write(line);continue
                row=line.rstrip("\n").split("\t")
                if row[0]=="chr20" and int(row[1])<=2000000:
                    row[2]=str(min(2000000,int(row[2])))
                    dest.write("\t".join(row)+"\n")
    for version,rev in REVISIONS.items():
        direct=work/("direct-"+version);direct.mkdir(exist_ok=True)
        released=work/("warp-"+rev)
        if phase=="initial":
            with zipfile.ZipFile(resources/(version+".zip")) as zipped:
                for name in zipped.namelist():
                    if name.endswith("/"):continue
                    source=released/name
                    assert zipped.read(name)==source.read_bytes()
                    path=direct/name;path.parent.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(source,path)
            for wrapper in (resources/version).glob("*.wdl"):
                shutil.copyfile(wrapper,direct/wrapper.name)
            dump(direct/"scatter.json","WarpTask",dict(interval_list=str(intervals),scatter_count=50,break_bands_at_multiples_of=0))
            s={"contamination_sites_"+ext:str(refs/("1000g.phase3.100k.b38.vcf.gz.dat."+("UD" if ext=="ud" else ext))) for ext in ("bed","ud","mu")}
            dump(direct/"contamination-resources.json","WarpTask",dict(bait_set_name="BroadExome",target_interval_list=str(intervals),preemptible_tries=0,**s))
            continue
        assert (bio/"NA12878.chr20.bam.bai").is_file()
        fasta=refs/"Homo_sapiens_assembly38.fasta";dct=refs/"Homo_sapiens_assembly38.dict"
        common=dict(input_bam=str(bio/"NA12878.chr20.bam"),input_bam_index=str(bio/"NA12878.chr20.bam.bai"),ref_fasta=str(fasta),ref_fasta_index=str(fasta)+".fai")
        dump(direct/"haplotype-caller.json","WarpTask",dict(**common,ref_dict=str(dct),preemptible_tries=0,interval_list=str(panel),vcf_basename="benchmark",make_gvcf=True,make_bamout=False,hc_scatter=50))
        previous=json.loads((direct/"c-contamination-resources/metadata.json").read_text())
        assert previous["status"]=="Succeeded"
        s={"contamination_sites_"+ext:previous["outputs"]["WarpTask.subsetted_contamination_"+ext] for ext in ["bed","ud","mu"]}
        dump(direct/"check-contamination.json","WarpTask",dict(**common,preemptible_tries=0,output_prefix="benchmark",contamination_underestimation_factor=0.75,**s))
        db=bio/"chr20-first2Mb.dbsnp138.vcf.gz"
        dump(direct/"bam-to-gvcf.json","VariantCalling",dict(**common,ref_dict=str(dct),calling_interval_list=str(panel),evaluation_interval_list=str(panel),haplotype_scatter_count=2,
             break_bands_at_multiples_of=0,dbsnp_vcf=str(db),dbsnp_vcf_index=str(db)+".tbi",base_file_name="NA12878",final_vcf_base_name="NA12878.complete",agg_preemptible_tries=0))


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--root",type=Path,required=True);a.add_argument("--resources",type=Path,required=True);a.add_argument("phase",choices=["initial","scientific"])
    args=a.parse_args();prepare(args.root.resolve(),args.resources.resolve(),args.phase)
