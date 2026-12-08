"""Retain the published P123 aggregate GWAS reference records with full object readback."""
import argparse, concurrent.futures, gzip, hashlib, json, subprocess
from pathlib import Path
BASE='gs://fhs-data/joehanes/omicsmatic/references/re2c/P123-v1/'
def main(root):
    from study_sources import CAT,BASE as GWAS
    root=root.resolve();ref=root/'refs'
    pmc='https://pmc-oa-opendata.s3.amazonaws.com/PMC13553293.1/'
    resources={ref/'41588_2026_2741_MOESM3_ESM.xlsx':pmc+'41588_2026_2741_MOESM3_ESM.xlsx',
               ref/'41588_2026_2741_MOESM1_ESM.pdf':pmc+'41588_2026_2741_MOESM1_ESM.pdf',
               ref/'PMC13553293.1.xml':pmc+'PMC13553293.1.xml',
               ref/'GCST003566_buildGRCh37.tsv.gz':CAT,
               ref/'GCST003566_buildGRCh37.tsv.gz-meta.yaml':CAT+'-meta.yaml',
               ref/'hum0197_v31_MS-gwas-v1_readme.txt':GWAS.rsplit('/',1)[0]+'/hum0197_v31_MS-gwas-v1_readme.txt'}
    for name in ['European','African','Japanese','CrossPop','Andlauer']:
        resources[root/'source-slices'/(name+'.tsv')]=(CAT if name=='Andlauer' else GWAS)+' (unaltered selected source records; selection in study_sources.py)'
    def save(item):
        p,source=item
        uri=BASE+p.name;result=subprocess.run(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],capture_output=True,text=True)
        if result.returncode:
            subprocess.run(['gcloud','storage','cp','--if-generation-match=0',p,uri],check=True)
        gen=subprocess.check_output(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],text=True).strip();assert gen.isdigit()
        data=subprocess.check_output(['gcloud','storage','cat',uri+'#'+gen]);assert data==p.read_bytes()
        return dict(uri=uri,generation=gen,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),source=source,complete_generation_readback=True,restore=['gcloud','storage','cp',uri+'#'+gen,p.name])
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(save,resources.items()))
    (root/'STUDY-REFERENCES.json').write_text(json.dumps(dict(status='PASS',objects=rows),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
