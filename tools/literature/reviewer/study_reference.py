"""Pin the reconstructed design alongside the three unchanged expansionhunter source references."""
import argparse,hashlib,json,subprocess
from pathlib import Path

def main(root):
    p=root/'refs/ZFHX3-fixed-interruption.json'
    uri='gs://fhs-data/joehanes/omicsmatic/references/reviewer/P179-v1/'+p.name
    c=subprocess.run(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],capture_output=True,text=True)
    if c.returncode:subprocess.run(['gcloud','storage','cp','--if-generation-match=0',p,uri],check=True)
    gen=subprocess.check_output(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],text=True).strip();assert gen.isdigit()
    blob=subprocess.check_output(['gcloud','storage','cat',uri+'#'+gen]);assert blob==p.read_bytes()
    ref=root/'STUDY-REFERENCES.json';r=json.loads(ref.read_bytes());base=[v for v in r['objects'] if v['uri']!=uri];assert len(base)==3
    r['objects']=base+[dict(uri=uri,generation=gen,bytes=len(blob),sha256=hashlib.sha256(blob).hexdigest(),source="Independent GRCh38 graph inferred from the P179 supplementary fixed-interruption model and the observed reference ACT. The authors released their single-block catalog as an image.",complete_generation_readback=True,restore=['gcloud','storage','cp',uri+'#'+gen,p.name])]
    ref.write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
