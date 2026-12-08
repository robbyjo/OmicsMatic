"""Retain the two reference-only P179 catalogs and genomic assembly sequence with full object readback."""
import argparse, gzip, hashlib, json, subprocess
from pathlib import Path
BASE='gs://fhs-data/joehanes/omicsmatic/references/expansionhunter/P179-v1/'
PDF='https://pmc-oa-opendata.s3.amazonaws.com/PMC10806739.1/mmc1.pdf'
def main(root):
    root=root.resolve();ref=root/'refs';fa=ref/'GRCh38-chr16.fa'
    zipped=ref/'GRCh38-chr16.fa.gz'
    if not zipped.exists():
        with zipped.open('wb') as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0,compresslevel=5) as out:out.write(fa.read_bytes())
    assert gzip.decompress(zipped.read_bytes())==fa.read_bytes()
    resources={ref/'P179-ZFHX3-hg19.json':PDF+'#page=22',ref/'P179-ZFHX3-hg38.json':PDF+'#page=22',zipped:'https://www.ebi.ac.uk/ena/cram/md5/db2d37c8b7d019caaf2dd64ba3a6f33a',ref/'GRCh38-chr16.fa.fai':'samtools faidx on the exact chr16 FASTA',root/'S5-distribution.tsv':PDF+'#page=21'}
    rows=[]
    for p,source in resources.items():
        uri=BASE+p.name;result=subprocess.run(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],capture_output=True,text=True)
        if result.returncode:
            subprocess.run(['gcloud','storage','cp','--if-generation-match=0',p,uri],check=True)
        gen=subprocess.check_output(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],text=True).strip();assert gen.isdigit()
        data=subprocess.check_output(['gcloud','storage','cat',uri+'#'+gen]);assert data==p.read_bytes()
        rows.append(dict(uri=uri,generation=gen,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),source=source,complete_generation_readback=True,restore=['gcloud','storage','cp',uri+'#'+gen,p.name]))
    (root/'STUDY-REFERENCES.json').write_text(json.dumps(dict(status='PASS',objects=rows,reference_fasta_sha256=hashlib.sha256(fa.read_bytes()).hexdigest(),reference_sequence_M5='db2d37c8b7d019caaf2dd64ba3a6f33a',restore_fasta='gzip -dc GRCh38-chr16.fa.gz > GRCh38-chr16.fa; restore its .fai beside it.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
