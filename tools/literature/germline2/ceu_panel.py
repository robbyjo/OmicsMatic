"""Prepare real CEU markers and controlled phase changes for a known copied haplotype."""
import argparse
from bisect import bisect_left
import gzip
import hashlib
import json
from pathlib import Path


def checksum(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1048576),b""):
            h.update(block)
    return h.hexdigest()


def read_map(path):
    bp,cm=[],[]
    for line in path.read_text().splitlines():
        chrom,_,genetic,physical=line.split()
        pos=int(physical)
        distance=float(genetic)
        if chrom!="22" or (bp and (pos<bp[-1] or distance<cm[-1])):
            raise ValueError("Unsorted chromosome 22 GRCh37 map")
        bp.append(pos)
        cm.append(distance)
    return bp,cm


def interpolate(pos,bp,cm):
    i=bisect_left(bp,pos)
    if i==0:
        return cm[0]
    if i==len(bp):
        return cm[-1]
    if bp[i]==pos:
        return cm[i]
    return cm[i-1]+(pos-bp[i-1])*(cm[i]-cm[i-1])/(bp[i]-bp[i-1])


def read_panel(vcf):
    samples,records=[],[]
    with gzip.open(vcf,"rt") as src:
        for line in src:
            if line.startswith("##"):
                continue
            row=line.rstrip("\r\n").split("\t")
            if row[0]=="#CHROM":
                samples=row[9:]
                continue
            chr_,pos,rs,ref,alt=row[:5]
            if (chr_!="22" or len(ref)!=1 or len(alt)!=1 or len(row)!=9+len(samples)
                    or row[8]!="GT" or any(x not in {"0|0","0|1","1|0","1|1"} for x in row[9:])):
                raise ValueError("Expected a complete phased biallelic chromosome 22 SNP panel")
            bits=bytes(int(x[k]) for x in row[9:] for k in (0,2))
            records.append((int(pos),rs,ref,alt,bits))
    if len(samples)!=99 or len(records)!=20115 or len(set(r[0] for r in records))!=len(records):
        raise ValueError("Unexpected CEU array cohort or duplicate marker positions")
    return samples,records


def prepare(refs,output):
    output.mkdir()
    vcf=refs/"ceu-array.vcf.gz"
    map_file=refs/"ceu.map"
    bp,cm=read_map(map_file)
    samples,records=read_panel(vcf)
    if [r[0] for r in records]!=sorted(r[0] for r in records):
        raise ValueError("Marker order differs from the chromosome map")
    with (output/"chr22.map").open("x") as out:
        for pos,distance in zip(bp,cm):
            out.write(f"{pos} 0 {distance:.15g}\n")
    n_words=len(records)//64
    begin=(n_words//3)*64
    stop=(2*n_words//3)*64
    truth=dict(donor_sample=samples[0],target_background=samples[1],donor_haplotype=0,
               start_index_zero_based=begin,stop_index_exclusive=stop,
               start_bp=records[begin][0],end_bp=records[stop-1][0],
               start_cm=interpolate(records[begin][0],bp,cm),end_cm=interpolate(records[stop-1][0],bp,cm))
    profiles={}
    for name,period in (("observed",0),("copied",0),("switch64",64),("switch32",32)):
        actual=name=="observed"
        sub=output/name
        sub.mkdir()
        ids=samples if actual else ["donor","target",samples[2],samples[3]]
        exchanged=0
        with (sub/"study.sample").open("x") as out:
            out.write("ID_1 ID_2 missing\n0 0 0\n")
            for ident in ids:
                out.write(f"{ident} {ident} 0\n")
        with (sub/"study.haps").open("x") as out:
            for i,(pos,rs,ref,alt,original) in enumerate(records):
                row=bytearray(original if actual else original[:8])
                if not actual and begin<=i<stop:
                    row[2]=row[0]
                    before=row[2]+row[3]
                    if period and ((i-begin)//period)%2:
                        exchanged+=int(row[2]!=row[3])
                        row[2],row[3]=row[3],row[2]
                    if row[2]+row[3]!=before:
                        raise ValueError("Phase swap changed a diploid genotype")
                out.write(f"22 {rs} {pos} {ref} {alt} "+" ".join(map(str,row))+"\n")
        profiles[name]=dict(individuals=len(ids),phase_exchange_period_markers=period,
                            heterozygous_phase_labels_exchanged=exchanged,
                            haps_sha256=checksum(sub/"study.haps"),sample_sha256=checksum(sub/"study.sample"))
    report=dict(reference_vcf_sha256=checksum(vcf),plink_map_sha256=checksum(map_file),
                g2_map_sha256=checksum(output/"chr22.map"),map_entries=len(bp),markers=len(records),
                complete_words=n_words,trailing_markers=len(records)%64,known_copied_tract=truth,profiles=profiles)
    (output/"inputs.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("references",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    prepare(args.references,args.output)
