"""Recover the eleven published paired SEQC2 Manta files and check their individual MD5s."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import requests

BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SVs/VCFs/"
SAMPLES=("EA_T_1","FD_T_1","FD_T_2","FD_T_3","IL_T_1","IL_T_2","IL_T_3","NC_T_1","NV_T_1","NV_T_2","NV_T_3")


def acquire(directory):
    directory.mkdir(exist_ok=True,parents=True)
    listing=requests.get(BASE,timeout=30);listing.raise_for_status()
    names=["tumor.illumina.manta."+r+".vcf.gz" for r in SAMPLES]
    released=sorted(f for f in re.findall('href="([^"]+)"',listing.text) if f.startswith("tumor.illumina.manta.") and f.endswith(".vcf.gz"))
    assert sorted(names)==released
    def one(name):
        url=BASE+name
        raw=requests.get(url,timeout=(20,120));raw.raise_for_status()
        md=requests.get(url+".md5",timeout=30);md.raise_for_status()
        digest=hashlib.md5(raw.content).hexdigest()
        assert digest in re.findall(r"\b[0-9a-fA-F]{32}\b",md.text)
        out=directory/name;out.write_bytes(raw.content)
        counts=Counter();filters=Counter();widths=Counter();version=[];header=None;refs=[]
        projection=directory/(name[:-7]+".sites.vcf")
        with gzip.open(out,"rt") as f,projection.open("w") as sites:
            for line in f:
                if line.startswith("##source="):version.append(line.rstrip())
                if line.startswith("##reference="):refs.append(line.rstrip())
                if line.startswith("#CHROM"):header=line.rstrip().split("\t")[9:]
                if line.startswith("##"):
                    sites.write(line);continue
                if line.startswith("#CHROM"):
                    sites.write("\t".join(line.rstrip().split("\t")[:8])+"\n");continue
                row=line.rstrip().split("\t")
                widths[len(row)]+=1;sites.write("\t".join(row[:8])+"\n")
                info=dict(k.split("=",1) if "=" in k else (k,True) for k in row[7].split(";"))
                counts[info["SVTYPE"]]+=1;filters[row[6]]+=1
        assert header and len(header)==1 and sum(counts.values())>0 and dict(widths)=={11:sum(counts.values())}
        return dict(url=url,bytes=len(raw.content),sha256=hashlib.sha256(raw.content).hexdigest(),published_md5=digest,
                    published_md5_verified=True,source_header=version,reference=refs,declared_sample_fields=header,observed_record_widths=dict(widths),site_projection_sha256=hashlib.sha256(projection.read_bytes()).hexdigest(),records=sum(counts.values()),classes=dict(counts),filters=dict(filters))
    with ThreadPoolExecutor(max_workers=4) as pool:data=dict(zip(SAMPLES,pool.map(one,names)))
    result=dict(status="PASS",cohort="HCC1395 breast cancer and HCC1395BL matched normal",technical_replicates=11,
                biological_pairs=1,source_study="10.1186/s13059-022-02816-6",callsets=data)
    (directory.parent/"REVIEW-SOURCES.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("directory",type=Path);acquire(p.parse_args().directory)
