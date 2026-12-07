"""Compare P180's two public SGDP comparators with independently reconstructed mitochondrial consensus calls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import statistics
import subprocess
import tempfile
import zipfile
from xml.etree import ElementTree as ET

WORKBOOK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc2.xlsx"
MASK = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
VERSIONS = ("2.1.16","2.1.25","2.4.0")
FILTERS = {"study-mq20": (20,20,10,.75), "strict": (30,30,20,.90)}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def output(args):
    return subprocess.check_output(args,text=True)


def study_calls(path):
    with zipfile.ZipFile(path) as z:
        strings=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        root=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    table=[]
    for row in root.findall(".//{*}row"):
        cells={}
        for c in row.findall("{*}c"):
            v=c.find("{*}v")
            if v is not None:
                cells[re.sub("[0-9]","",c.get("r"))]=strings[int(v.text)] if c.get("t")=="s" else v.text
        if cells.get("A")=="Sample ID":
            assert cells["M"]=="mtDNA Haplogroup" and cells["P"]=="Study"
        if cells.get("M") and cells.get("P") not in (None,"Study"):
            table.append((cells["A"],cells["M"],cells["P"].strip()))
    assert len(table)==36
    original={n:h for n,h,s in table if "2016" in s and ("mallik" in s.lower() or "mallick" in s.lower())}
    assert len(original)==2
    return original


def textual_report(path):
    with path.open() as f:
        return {row["SampleID"]:row["Haplogroup"] for row in csv.DictReader(f,delimiter="\t")}


def run(args):
    root=args.private_root.resolve()
    acquisition=json.loads((root/"SGDP/acquisition.json").read_text())
    known=study_calls(root/"P180-Table-S1.xlsx")
    record={"study":"P180","status":"PASS","producer_sha256":sha(args.jar),"published_wgs_rows":36,
            "newly_sequenced":34,"study_comparators":2,"public_wgs_comparators_reanalysed":2,
            "workbook_url":WORKBOOK,"workbook_sha256":sha(root/"P180-Table-S1.xlsx"),
            "bams_url":acquisition["source"],"public_metadata_url":acquisition["metadata"],
            "scan_headers":acquisition["tar_header_count"],"http_payload_bytes":acquisition["bytes_read"],
            "complete_tar_bytes":acquisition["archive_bytes"],"saved_mt_bam_bytes":sum(m["bytes"] for m in acquisition["members"]),
            "public_status":"Both matched source metadata X=FullyPublic, ENA pointers, WGS worksheet identifiers and BAM read-group SM",
            "samtools":subprocess.check_output(["samtools","--version-only"]).decode("ascii").strip(),"filters":[],"comparisons":[]}
    assert record["producer_sha256"]==args.sha256
    keys={m["filename"].removesuffix(".MT.bam"):m for m in acquisition["members"]}
    assert set(keys)==set(known)
    study_sequences={}
    result=root/args.run_name
    result.mkdir(mode=0o700,exist_ok=False)
    for tag,(mq,bq,depth,frac) in FILTERS.items():
        destination=result/tag
        destination.mkdir()
        fasta=destination/"samples.fa"
        seqs={};coverage=[]; med_depth=[]; retained_reads=[]
        for index,(sid,meta) in enumerate(sorted(keys.items()),1):
            bam=root/"SGDP"/meta["filename"]
            assert sha(bam)==meta["sha256"] and meta["consent"]=="X"
            subprocess.run(["samtools","quickcheck",str(bam)],check=True)
            headers=output(["samtools","view","-H",str(bam)]).splitlines()
            rgs=[r.split("\t") for r in headers if r.startswith("@RG")]
            assert rgs and all("SM:"+sid in r for r in rgs)
            assert any(s.startswith("@SQ\tSN:MT\tLN:16569") for s in headers) and sum(s.startswith("@SQ") for s in headers)>80
            if not Path(str(bam)+".bai").is_file():
                subprocess.run(["samtools","index",str(bam)],check=True)
            seq=output(["samtools","consensus","-r","MT","-a","-m","simple","--ff",MASK,"--min-MQ",str(mq),
                        "--min-BQ",str(bq),"-d",str(depth),"-c",str(frac),str(bam)]).splitlines()
            assert seq[0].startswith(">MT") and len(seq)>1
            dna="".join(seq[1:]).upper()
            assert 16300<=len(dna)<=16900 and set(dna)<=set("ACGTN")
            unambiguous=sum(dna.count(b) for b in "ACGT")
            assert unambiguous/len(dna)>.98
            seqs[sid]=dna
            # depth uses -J for deletions, -s to count overlapping paired bases once,
            # and quality/flag filters matching the consensus eligibility.
            dp=[int(x.split("\t")[2]) for x in output(["samtools","depth","-a","-J","-s","-r","MT","-Q",str(mq),
                                                          "-q",str(bq),"-G","SUPPLEMENTARY",str(bam)]).splitlines()]
            assert len(dp)==16569
            coverage.append(sum(v>=depth for v in dp));med_depth.append(statistics.median(dp))
            retained_reads.append(int(output(["samtools","view","-c","-q",str(mq),"-F",MASK,str(bam),"MT"]).strip()))
        fasta.write_text("".join(">"+k+"\n"+v+"\n" for k,v in seqs.items()))
        study_sequences[tag]=seqs
        record["filters"].append(dict(name=tag,minimum_mapping_quality=mq,minimum_base_quality=bq,minimum_depth=depth,
                                       minimum_fraction=frac,excluded_sam_flags=MASK,records=2,
                                       total_passing_mapped_reads=sum(retained_reads),
                                       callable_ACGT_bases=sum(sum(s.count(b) for b in "ACGT") for s in seqs.values()),
                                       emitted_bases_including_N=sum(map(len,seqs.values())),
                                       reference_positions_meeting_depth_of_33138=sum(coverage),
                                       median_per_base_depth_range=[min(med_depth),max(med_depth)]))
        for version in VERSIONS:
            engine=args.runtimes/version/"haplogrep.jar"
            direct=destination/("direct-"+version);direct.mkdir()
            original=direct/"classifications.tsv"
            with tempfile.TemporaryDirectory(dir=direct) as work, (direct/"runtime.log").open("w") as log:
                cmd=["java","-Djava.io.tmpdir="+work,"-jar",str(engine)]+(["classify"] if version=="2.4.0" else [])
                subprocess.run(cmd+["--in",str(fasta),"--format","fasta","--phylotree","17","--out",str(original)],
                               stdout=log,stderr=subprocess.STDOUT,cwd=work,check=True)
            packaged=destination/("packaged-"+version)
            with (destination/("packaged-"+version+".console")).open("w") as log:
                subprocess.run(["java","-jar",str(args.jar),"haplogrep","classify-original","--release",version,
                                "--haplogrep-jar",str(engine),"--phylotree","17","--input",str(fasta),"--format","fasta",
                                "--out",str(packaged)],stdout=log,stderr=subprocess.STDOUT,check=True)
            assert original.read_bytes()==(packaged/"classifications.tsv").read_bytes()
            observed=textual_report(original)
            assert set(observed)==set(known)
            record["comparisons"].append(dict(filter=tag,release=version,tree="17",reference="rCRS",metric="kulczynski",
                     direct_packaged_identical=True,subjects=len(known),exact_label_matches=sum(v==known[k] for k,v in observed.items()),
                     same_or_more_specific_textual_labels=sum(v.startswith(known[k]) for k,v in observed.items()),
                     same_first_letter=sum(v[0]==known[k][0] for k,v in observed.items())))
    record["filter_settings_identical_consensus_sequences"]=sum(study_sequences["strict"][k]==v for k,v in study_sequences["study-mq20"].items())
    record["scope"]="Two previously published Mallick comparators in the 36-member WGS worksheet; neither of these is one of the 34 newly sequenced participants. Independent dominant-allele consensus with indels and missing bases from full MT reads extracted after nuclear and decoy competitive mapping to hs37d5. Original per-sample GATK genotypes, HaploGrep patch and original analyst settings were not deposited."
    record["individual_outputs"]="Private on the authorized analysis host"
    args.record.write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("private-root","jar","runtimes","record"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--run-name",required=True)
    p.add_argument("--sha256",required=True)
    run(p.parse_args())
