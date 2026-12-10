"""Prepare and cross-check the P001 deposited transcriptome, annotation controls and study metadata."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tarfile
import urllib.request
import zipfile

ZENODO="https://zenodo.org/api/records/17886707"
TRANSCRIPT="NAC_SeRP_without_data/Database/C_elegans.WBcel235_21bpREALutr.fa"
ZIP_SHA="9900516db5ef27ba5a77101c8adceabda5141e812385050c7e67cbed1f823f44"
TRANSCRIPT_SHA="2209fcc4c727fa34789af6c52d4f8a03319937e6f48f52876be9b3395dff4364"
PREVIOUS="gs://fhs-data/joehanes/omicsmatic/references/ribowaltz/P001-study-v1/"
REFERENCE={
    "ncrna.fa.gz":("Caenorhabditis_elegans.WBcel235.ncrna.fa.gz","1796748318633520","851173a48dd5226a7264ddd6946cd0e21b3c4bb9d6d9ddf876f69e7e9f2bcf39"),
    "GSM8196128.soft":("GSM8196128.soft","1796748319535633","53ac8b5fe346a9c991438d21c83b270d5b4d425a91cfaea94102789c9f189abd"),
    "GSM8196128_WT2_A.codon.txt.gz":("GSM8196128_WT2_A.codon.txt.gz","1796748321813973","eb9f9a1867c2f98b8d5db2ad6cd04cc535f7faf8981431b3ee061392d446c7ac"),
    "cutadapt-1.4.2.tar.gz":("cutadapt-1.4.2.tar.gz","1796748326202468","61061ddb9abd78d7ce0c7da969aae6404fd7e31b30dc9bf4f637993a09a16844"),
    "ENA-PRJNA1098719.tsv":("ENA-PRJNA1098719.tsv","1796748319069353","9d23fa499271c082cba0a704fc6d33d44decc08975d4465749b17ae776620d09")
}

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def entries(lines):
    result={}
    for line in lines:
        if line.startswith(b">"):
            key=line[1:].strip().split()[0]
            assert key not in result
            result[key]=[]
        else: result[key].append(line.strip().upper())
    return {k:b"".join(v) for k,v in result.items()}

def main(stage):
    refs=stage/"refs"
    refs.mkdir(exist_ok=True)
    mpath=stage/"zenodo.json"
    if not mpath.exists():
        urllib.request.urlretrieve(ZENODO,mpath)
    metadata=json.loads(mpath.read_bytes())
    f,=metadata["files"]
    archive=stage/f["key"]
    if not archive.exists():
        subprocess.run(["curl","-fsSL","--retry","3",f["links"]["self"],"-o",str(archive)],check=True)
    assert sha(archive)==ZIP_SHA
    with zipfile.ZipFile(archive) as z:
        source=[n for n in z.namelist() if not n.startswith("__MACOSX") and not n.endswith("/") and not n.endswith(".DS_Store")]
        with (refs/"transcripts.fa").open("wb") as out: out.write(z.read(TRANSCRIPT))
        assert sha(refs/"transcripts.fa")==TRANSCRIPT_SHA
        scripts=[n for n in source if n.endswith((".R",".Rhistory"))]
        alignment_names=[n for n in source if re.search(r"rRNA|[.](?:sam|bam|fastq|fq|sh)(?:[.]gz)?$",n,re.I)]
        alignment_code=[n for n in scripts if re.search(rb"bowtie|fastx|cutadapt|riboWaltz",z.read(n),re.I)]
        assert not alignment_names and not alignment_code
    reused={}
    for name,(obj,gen,expected) in REFERENCE.items():
        path=refs/name
        uri=PREVIOUS+obj+"#"+gen
        if not path.exists():
            subprocess.run(["gcloud","storage","cp",uri,str(path)],check=True)
        assert sha(path)==expected
        reused[name]=dict(exact_object=uri,sha256=expected,bytes=path.stat().st_size)
    with gzip.open(refs/"ncrna.fa.gz","rb") as stream,(refs/"rrna.fa").open("wb") as out:
        keep=False
        for l in stream:
            if l.startswith(b">"):keep=(b"gene_biotype:rRNA " in l or b"transcript_biotype:rRNA " in l)
            if keep:out.write(l)
    # The GEO codon counts independently identify every ordered base by gene ID.
    author=entries((refs/"transcripts.fa").read_bytes().splitlines())
    deposited={}
    import itertools
    with gzip.open(refs/"GSM8196128_WT2_A.codon.txt.gz","rb") as inf:
        for tx,row_group in itertools.groupby(inf,lambda row:row.partition(b"\t")[0]):
            sequence=bytearray()
            for i,row in enumerate(row_group):
                _,pos,codon,_=row.rstrip().split(b"\t")
                assert int(float(pos))==i-7 and len(codon)==3
                sequence.extend(codon)
            deposited[tx]=bytes(sequence)
    assert len(author)==len(deposited)==20145 and author==deposited
    rr=entries((refs/"rrna.fa").read_bytes().splitlines())
    report=dict(status="PASS",zenodo=dict(doi=metadata["doi"],license=metadata["metadata"]["license"]["id"],
                archive=f["key"],bytes=f["size"],md5=f["checksum"],sha256=ZIP_SHA,
                download=f["links"]["self"],member=TRANSCRIPT,member_sha256=TRANSCRIPT_SHA,
                member_bytes=(refs/"transcripts.fa").stat().st_size,nonmetadata_files=len(source),
                inspected_r_scripts_and_histories=len(scripts),alignment_input_or_command_files=alignment_names,
                scripts_or_histories_naming_alignment_or_trimming_tools=alignment_code),
                reference=dict(transcripts=len(author),total_bases=sum(map(len,author.values())),
                               identical_GEO_codon_sequences_by_ID=len(deposited),same_fastA_and_GEO_order=list(author)==list(deposited),
                               rrna_transcripts=len(rr),rrna_bases=sum(map(len,rr.values())),rrna_sha256=sha(refs/"rrna.fa")),
                previously_archived_references=reused,geo_sample="GSM8196128",geo_series="GSE263661",
                study_fastq=dict(run="SRR28617935",all_run_records=41341666,other_sample_run="SRR28617934",
                        all_other_run_records=69479410,source="https://www.ebi.ac.uk/ena/browser/view/PRJNA1098719"),
                method="GEO supplies exact transcript flags and adapter. The 22 release-114 annotated rRNAs and unstranded two-mismatch depletion are explicit reconstruction choices.")
    (stage/"STUDY-SOURCES.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    a=p.parse_args()
    main(a.stage)
