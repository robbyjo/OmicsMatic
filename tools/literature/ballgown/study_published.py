"""Compare the 16 public GEO TPM columns to supplemental Table S16 using only unambiguous gene symbols."""
import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile
import urllib.request

SOURCES={
    "mmc2.xlsx":"https://pmc-oa-opendata.s3.amazonaws.com/PMC11339655.1/mmc2.xlsx",
    "geo.tar":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272900/suppl/GSE272900_RAW.tar",
    "family.soft.gz":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272900/soft/GSE272900_family.soft.gz",
}
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources",type=Path,required=True);parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args();src=args.sources
    src.mkdir(exist_ok=True,parents=True)
    for f,u in SOURCES.items():
        if not (src/f).exists():
            urllib.request.urlretrieve(u,src/f)
    soft=gzip.decompress((src/"family.soft.gz").read_bytes()).decode().replace("\r","")
    samples={}
    for block in re.split(r"(?m)^\^SAMPLE = ",soft)[1:]:
        gsm,body=block.split("\n",1)
        label=re.search(r"(?m)^!Sample_title = iNeuron Day (\d+) Rep (\d+)$",body)
        sup=re.findall(r"(?m)^!Sample_supplementary_file_\d+ = (\S+)$",body)
        assert label and len(sup)==1 and sup[0].endswith("_quant.genes.txt.gz")
        assert "Salmon was used to generate read counts" in body
        samples[Path(sup[0]).name]="Day"+label[1]+"_Rep"+label[2]
    assert len(samples)==16
    with tempfile.TemporaryDirectory(dir=src) as tmp:
        table=Path(tmp)/"s16.tsv"
        r='a<-commandArgs(TRUE);x<-readxl::read_excel(a[1],sheet="Table S16",skip=3);options(digits=17);write.table(x,a[2],row.names=FALSE,quote=FALSE,sep="\\t",na="")'
        subprocess.run(["Rscript","--vanilla","-e",r,str(src/"mmc2.xlsx"),str(table)],check=True)
        with table.open() as f:s16=list(csv.DictReader(f,delimiter="\t"))
    symbols=collections.Counter(row["Gene Symbol"] for row in s16)
    headers={i.replace(" ",""):i for i in s16[0] if i.startswith("Day")}
    assert set(headers)==set(samples.values()) and len(s16)==len({row["Ensembl ID"] for row in s16})==33815
    tpm_checks=collections.Counter(); geneset=None; common=None; counts=[]; total=0; nonzero=0
    tolerances=[0,0.0000005,0.00001,0.0005,0.005,0.05,0.5]
    with tarfile.open(src/"geo.tar") as archive:
        members=[m for m in archive if m.isfile()]
        assert {m.name for m in members}==set(samples)
        for member in members:
            with gzip.GzipFile(fileobj=archive.extractfile(member)) as binary:
                inp=csv.DictReader(io.TextIOWrapper(binary),delimiter="\t")
                assert inp.fieldnames==["Name","Length","EffectiveLength","TPM","NumReads"]
                data={}
                for row in inp:
                    assert row["Name"] not in data
                    data[row["Name"]]=float(row["TPM"])
            counts.append(len(data))
            if geneset is None:
                geneset=set(data)
                common={k for k,v in symbols.items() if k and v==1 and k in geneset}
            assert set(data)==geneset
            col=headers[samples[member.name]]
            for row in s16:
                symbol=row["Gene Symbol"]
                if symbol not in common:continue
                assert row[col]!=""
                a=float(row[col]);b=data[symbol];total+=1
                nonzero+=a!=0 or b!=0
                for tol in tolerances:
                    tpm_checks[str(tol)]+=abs(a-b)<=tol
    assert total==len(common)*16
    result=dict(status="PASS",scope="Descriptive comparison of already released expression tables; these TPM columns are outside Ballgown’s reported role.",
                source_objects=[dict(file=k,url=v,bytes=(src/k).stat().st_size,sha256=digest(src/k)) for k,v in SOURCES.items()],
                samples=len(samples),sample_key="GEO title day and replicate joined to workbook column, removing spaces",
                caption_discrepancy="The S16 prose says day 21; its column headings and GEO titles both say day 20.",
                source_schema="Name, Length, EffectiveLength, TPM, NumReads; 16 submitter Salmon gene tables. No Ballgown ctab files.",
                workbook_genes=len(s16),distinct_geo_names=len(geneset),geo_rows_by_sample=sorted(set(counts)),unique_matched_symbols=len(common),
                workbook_rows_missing_symbol=symbols[""],workbook_rows_with_ambiguous_symbol=sum(v for k,v in symbols.items() if k and v>1),
                workbook_rows_without_geo_unique_symbol=sum(1 for k,v in symbols.items() if k and v==1 and k not in geneset),
                unmodified_ensembl_ids_matching_geo=sum(row["Ensembl ID"] in geneset for row in s16),
                compared_tpm_values=total,comparisons_nonzero_in_either_source=nonzero,
                tpm_agreement_by_absolute_tolerance=dict(tpm_checks),no_remapping_or_imputation=True)
    with args.out.open("x",encoding="utf8") as out:json.dump(result,out,indent=2);out.write("\n")
if __name__=="__main__":main()
