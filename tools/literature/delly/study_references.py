"""Generation-pin the published SEQC2 truth and compare two public hg38 chromosome 21 references."""
import argparse,gzip,hashlib,json,subprocess
from pathlib import Path
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/"
SEQ="metilene/P174-healthy-atlas-v1/chr21.fa.gz"
XLS="13059_2022_2816_MOESM4_ESM.xlsx"
def sha(b):return hashlib.sha256(b).hexdigest()
def verify(uri,generation,digest,source,local):
    address=uri+'#'+generation
    data=subprocess.check_output(['gcloud','storage','cat',address])
    assert sha(data)==digest
    return dict(uri=uri,generation=generation,bytes=len(data),sha256=digest,source=source,complete_generation_readback=True,restore=['gcloud','storage','cp',address,local]),data
def main(root):
    proj=PREFIX+'delly/HCC1395-SEQC2-v1/'+XLS
    x=root/'refs'/XLS
    p=subprocess.run(['gcloud','storage','objects','describe',proj,'--format=value(generation)'],capture_output=True,text=True)
    if p.returncode:
        subprocess.run(['gcloud','storage','cp','--if-generation-match=0',x,proj],check=True)
    gen=subprocess.check_output(['gcloud','storage','objects','describe',proj,'--format=value(generation)'],text=True).strip()
    assert gen.isdigit()
    entry,_=verify(proj,gen,sha(x.read_bytes()),'https://pmc-oa-opendata.s3.amazonaws.com/PMC9746098.1/'+XLS,XLS)
    fasta,compressed=verify(PREFIX+SEQ,'1796709589064504','c979ca1e5065c2521a50773473e0d0cc018fd6f3e9bb3aa90493fe7b45d57d1b','https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz','chr21.fa.gz')
    seq=b''.join(gzip.decompress(compressed).splitlines()[1:]).upper()
    local=b''.join((root/'panel/chr21.fa').read_bytes().splitlines()[1:]).upper()
    differences=sum(a!=b for a,b in zip(local,seq)); assert len(local)==len(seq) and differences>0
    fasta.update(bases=len(seq),uppercase_sequence_md5=hashlib.md5(seq).hexdigest(),matches_official_seqc2_GRCh38_d1_vd1_chr21=False,differing_bases=differences)
    path=root/'refs/SEQC2-GRCh38.d1.vd1.chr21.fa.gz'
    path.write_bytes(gzip.compress((root/'panel/chr21.fa').read_bytes(),mtime=0))
    target=PREFIX+'delly/HCC1395-SEQC2-v1/'+path.name
    p=subprocess.run(['gcloud','storage','objects','describe',target,'--format=value(generation)'],capture_output=True,text=True)
    if p.returncode:subprocess.run(['gcloud','storage','cp','--if-generation-match=0',path,target],check=True)
    gen=subprocess.check_output(['gcloud','storage','objects','describe',target,'--format=value(generation)'],text=True).strip()
    exact,_=verify(target,gen,sha(path.read_bytes()),'https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/technical/reference_genome/GRCh38/GRCh38.d1.vd1.fa',path.name)
    exact.update(bases=len(local),uppercase_sequence_md5=hashlib.md5(local).hexdigest(),reference_used_for_genotyping=True)
    fasta['reference_used_for_genotyping']=False
    (root/'STUDY-REFERENCES.json').write_text(json.dumps(dict(status='PASS',objects=[entry,exact],compared_existing_reference=fasta,retention='Participant clinical workbooks, the original VCFs and all derived genotypes remain private on the authorized research host. The shared objects are the open reference-result table for the HCC1395 cell line and the public assembly chromosome.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
