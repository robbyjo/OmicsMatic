"""Restore Ensembl release 110 and prepare a versioned, independent gene-body BED for P089."""
import argparse, gzip, hashlib, json, re, subprocess
from pathlib import Path
REF='gs://fhs-data/joehanes/omicsmatic/references/suppa2/P201/Homo_sapiens.GRCh38.110.gtf.gz'
GEN='1796682029846231'
SHA='5d3c363835bda4cf8ba025f728b190f69d454e894514bb3c81123efdb15ef1b9'
OBJECT='gs://fhs-data/joehanes/omicsmatic/references/manta/P089/Ensembl-110-BCL2-MYC-gene-bodies.bed'
def guide(uri,gen,data,source,name):
    return dict(uri=uri,generation=gen,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),source=source,complete_generation_readback=True,restore=['gcloud','storage','cp',uri+'#'+gen,name])
def main(root):
    root=root.resolve();ref=root/'refs';ref.mkdir(exist_ok=True)
    src='Homo_sapiens.GRCh38.110.gtf.gz'
    data=subprocess.check_output(['gcloud','storage','cat',REF+'#'+GEN])
    assert len(data)==54325732 and hashlib.sha256(data).hexdigest()==SHA
    names={'ENSG00000171791':'BCL2','ENSG00000136997':'MYC'}
    hits={}
    for line in gzip.decompress(data).splitlines():
        f=line.split(b'\t')
        if len(f)!=9 or f[2]!=b'gene':continue
        m=re.search(rb'gene_id "([^"]+)"',f[8])
        if not m or m[1].decode() not in names:continue
        name=names[m[1].decode()];assert ('gene_name "'+name+'"').encode() in f[8]
        assert name not in hits;hits[name]=('chr'+f[0].decode(),int(f[3])-1,int(f[4]),name)
    assert set(hits)==set(names.values())
    bed=ref/'Ensembl-110-BCL2-MYC-gene-bodies.bed'
    bed.write_text(''.join('\t'.join(map(str,hits[n]))+'\n' for n in sorted(hits)))
    p=subprocess.run(['gcloud','storage','objects','describe',OBJECT,'--format=value(generation)'],capture_output=True,text=True)
    if p.returncode:subprocess.run(['gcloud','storage','cp','--if-generation-match=0',bed,OBJECT],check=True)
    g=subprocess.check_output(['gcloud','storage','objects','describe',OBJECT,'--format=value(generation)'],text=True).strip()
    assert g.isdigit();restored=subprocess.check_output(['gcloud','storage','cat',OBJECT+'#'+g]);assert restored==bed.read_bytes()
    (root/'STUDY-REFERENCES.json').write_text(json.dumps(dict(status='PASS',objects=[guide(REF,GEN,data,'https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/'+src,src),guide(OBJECT,g,restored,'Extracted gene features from the verified Ensembl release 110 GTF. Converted one-based closed GTF positions to zero-based half-open BED; prefixed canonical autosome names with chr.',bed.name)],genes=hits),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
