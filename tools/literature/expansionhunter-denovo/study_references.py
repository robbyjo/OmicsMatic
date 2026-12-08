"""Retain the P179 discovery tables and regional benchmark references with full object readback."""
import argparse, concurrent.futures, gzip, hashlib, json, subprocess
from pathlib import Path
BASE='gs://fhs-data/joehanes/omicsmatic/references/expansionhunter-denovo/P179-v1/'
PDF='https://pmc-oa-opendata.s3.amazonaws.com/PMC10806739.1/mmc1.pdf'
def main(root):
    root=root.resolve();ref=root/'refs';fa=ref/'GRCh38-chr13.fa'
    zipped=ref/'GRCh38-chr13.fa.gz'
    if not zipped.exists():
        with zipped.open('wb') as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0,compresslevel=5) as out:out.write(fa.read_bytes())
    assert gzip.decompress(zipped.read_bytes())==fa.read_bytes()
    resources={zipped:'https://www.ebi.ac.uk/ena/cram/md5/a5437debe2ef9c9ef8f3ea2874ae1d82',ref/'GRCh38-chr13.fa.fai':'samtools faidx on verified assembly reference',root/'P179-S1.tsv':PDF+'#page=19',root/'as_printed/candidates.tsv':PDF+'#page=19',ref/'FGF14.fa':'20,152-bp interval from the verified chromosome 13 reference',ref/'ZFHX3.fa':'https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr16;start=72777694;end=72797757',ref/'STRchive.hg38.json':'https://raw.githubusercontent.com/dashnowlab/STRchive/fc170ec35586a8d9a75ff5147a8adcc62b96ae15/data/catalogs/STRchive-disease-loci.hg38.expansionhunter.json'}
    def save(item):
        p,source=item
        uri=BASE+p.name;result=subprocess.run(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],capture_output=True,text=True)
        if result.returncode:
            subprocess.run(['gcloud','storage','cp','--if-generation-match=0',p,uri],check=True)
        gen=subprocess.check_output(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],text=True).strip();assert gen.isdigit()
        data=subprocess.check_output(['gcloud','storage','cat',uri+'#'+gen]);assert data==p.read_bytes()
        return dict(uri=uri,generation=gen,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),source=source,complete_generation_readback=True,restore=['gcloud','storage','cp',uri+'#'+gen,p.name])
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(save,resources.items()))
    (root/'STUDY-REFERENCES.json').write_text(json.dumps(dict(status='PASS',objects=rows,reference_fasta_sha256=hashlib.sha256(fa.read_bytes()).hexdigest(),reference_sequence_M5='a5437debe2ef9c9ef8f3ea2874ae1d82',restore_fasta='gzip -dc GRCh38-chr13.fa.gz > GRCh38-chr13.fa; restore its .fai beside it.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
