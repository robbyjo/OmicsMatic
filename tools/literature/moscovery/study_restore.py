"""Restore exact GRCh38 indices and the public GIAB SureSelect v5 exome on an analysis host."""
import argparse,base64,concurrent.futures,hashlib,json,os,shutil,subprocess
from pathlib import Path
from urllib.request import Request,urlopen

BROAD={"alt":{"uri":"gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.alt#1575676516489805","bytes":487553,"md5_base64":"sH5lqkQlvDZRQXVvXJgyjA==","sha256":"d9254da07b8030e26129dc29d9d02b9c30a360b233a367ce041691c00407d510"},"amb":{"uri":"gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.amb#1575676516504704","bytes":20199,"md5_base64":"5NxP23NYGY4IRxBlmVIKqQ==","sha256":"4199db9e913e372b2dae4ac17723def657f696daf71024b66f6b695947918c77"},"ann":{"uri":"gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.ann#1575676516518309","bytes":455474,"md5_base64":"r2Ee0LuUh/sbpKoafnrSHA==","sha256":"49231cd8462826afe424aeb20b6b2b9ecff32ff1a90f88f5d5f3c1a0cfb9ba99"},"bwt":{"uri":"gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.bwt#1575676516703507","bytes":3217347004,"md5_base64":"fwyNz8hrfCzj46VBGNaPvQ==","sha256":"a01ecc6bfae7abcf3542f68314da843d5594f8b8cf3eb7799371ac3e99231754"},"pac":{"uri":"gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.pac#1575676516584835","bytes":804336731,"md5_base64":"F4hip5sEOi+XTvEOOHfvhg==","sha256":"5dd6629f95e9765a19821fd1ffc3e883e5af177527a220a6b72a4e5e492114dc"},"sa":{"uri":"gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta.64.sa#1575676516653931","bytes":1608673512,"md5_base64":"kaXV7TmG24p0eC5fRRnrXw==","sha256":"b87d29d937b58dfde9943d8300ab0f9490bae5ba4ddc54726da023aeebd48da4"}}
ROOT="gs://gcp-public-data--broad-references/hg38/v0/"
FASTA="Homo_sapiens_assembly38.fasta"
SRA="SRR2962669"
def hashes(path):
    m=hashlib.md5();h=hashlib.sha256()
    with path.open('rb') as data:
        while b:=data.read(8<<20):m.update(b);h.update(b)
    return m.digest(),h.hexdigest()
def retrieve(stage,job):
    name,uri,n,expected_md5,expected_sha=job
    local=stage/name
    local.parent.mkdir(exist_ok=True,parents=True)
    if not local.exists():
        tmp=local.with_name(local.name+'.partial')
        if uri.startswith("gs://"): subprocess.run(['gcloud','storage','cp',uri,str(tmp)],check=True,stdout=subprocess.DEVNULL)
        else:subprocess.run(['curl','--fail','--location','--silent','--show-error','--retry','4','--output',str(tmp),uri],check=True)
        m,h=hashes(tmp)
        assert tmp.stat().st_size==n and m.hex()==expected_md5 and (not expected_sha or h==expected_sha),(name,n,m.hex(),h)
        os.rename(tmp,local)
    else:
        m,h=hashes(local)
        assert local.stat().st_size==n and m.hex()==expected_md5 and (not expected_sha or h==expected_sha)
    print("verified",name,n,h,flush=True)
    return dict(file=name,origin=uri,bytes=n,md5=m.hex(),sha256=h)
def main(stage):
    jobs=[('ref/'+FASTA,ROOT+FASTA+'#1575676516681666',3249912778,base64.b64decode('f/E0lT3MqMiZdFO7uAtrXg==').hex(),'93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564'),
          ('ref/'+FASTA+'.fai',ROOT+FASTA+'.fai#1575676516578189',160928,base64.b64decode('92NxsRNzSlbN4ja8A3LeCg==').hex(),''),
          (SRA+'.sra','https://sra-pub-run-odp.s3.amazonaws.com/sra/'+SRA+'/'+SRA,8735120429,'c3907365aa48760fdfdedde60b67f068','')]
    jobs += [('ref/'+FASTA+'.64.'+k,r['uri'],r['bytes'],base64.b64decode(r['md5_base64']).hex(),r['sha256']) for k,r in BROAD.items()]
    with concurrent.futures.ThreadPoolExecutor(4) as workers:
        records=list(workers.map(lambda j:retrieve(stage,j),jobs))
    (stage/'reference-source-checks.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage',type=Path,required=True);main(p.parse_args().stage)
