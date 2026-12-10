"""Retain compact public P212 sources and byte-preserving extracts in an immutable reference ZIP."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZIP_STORED, ZipFile, ZipInfo

URI='gs://fhs-data/joehanes/omicsmatic/references/apex/P212-skeletal-muscle-v1/study.zip'
RECORD='https://zenodo.org/records/16647432'
PUBLISHER='https://ars.els-cdn.com/content/image/1-s2.0-S0002929725003593-mmc2.xlsx'
PINS={'SuppTable2_SkeleMuscleLeadVariants_hg38.txt':'73f36ca2f028b7baec78f21c7a09387ba16983aab835a71037e028a8d0a217a4',
      'SuppTable3_SkeleMuscleLeadVariants_hg19.txt':'58d6bdcb4f2e1036cdf4705a57ea57679032fffaf607988116b83984fe669a80',
      PUBLISHER.rsplit('/',1)[-1]:'1659ceb004cd920a6e610846414fbdaf4b11ff736d23c90921f2df9d1569c914'}


def sha(b):return hashlib.sha256(b).hexdigest()


def run(src,sel,out):
    report=json.loads((sel/'STUDY-EXTRACTION.json').read_bytes())
    pins=dict(PINS)
    for r in report['releases']:pins.update(r['retained_sha256'])
    members={}
    bundle=out/'study.zip'
    with ZipFile(bundle,'x') as z:
        for name,pin in sorted(pins.items()):
            original=name in PINS
            rel=('sources/' if original else 'selected/')+name
            content=((src if original else sel)/name).read_bytes()
            if sha(content)!=pin:raise ValueError('Source digest mismatch: '+name)
            e=ZipInfo(rel);e.create_system=3;e.external_attr=0o100644<<16;e.compress_type=ZIP_STORED
            z.writestr(e,content)
            member={'bytes':len(content),'sha256':pin}
            if name.startswith('SuppTable'):member['source']=RECORD+'/files/'+name+'?download=1'
            elif original:member['source']=PUBLISHER
            else:member['source']='See STUDY-EXTRACTION.json and study_extract.py'
            members[rel]=member
    b=bundle.read_bytes()
    cp=subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(bundle),URI],text=True,capture_output=True)
    if cp.returncode and '412' not in cp.stderr:raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',URI,'--format=json']))
    exact=URI+'#'+str(meta['generation'])
    readback=subprocess.check_output(['gcloud','storage','cat',exact])
    if readback!=b or int(meta['size'])!=len(b):raise ValueError('Exact-generation full readback mismatch')
    j={'status':'PASS','study':'P212','publication':'10.1016/j.ajhg.2025.09.003','zenodo_doi':'10.5281/zenodo.16647432',
       'object':exact,'generation':str(meta['generation']),'bytes':len(b),'sha256':sha(b),'gcs_crc32c':meta['crc32c_hash'],
       'complete_exact_generation_readback':True,'members':members,'restore':['gcloud','storage','cp',exact,'study.zip'],
       'unpack':['python3','-m','zipfile','-e','study.zip','restored'],'whole_archive_sources':[
           {'url':RECORD+'/files/'+r['file']+'?download=1','bytes':r['bytes'],'sha256':r['sha256'],'md5':r['zenodo_md5']} for r in report['releases']]}
    with (out/'STUDY-REFERENCES.json').open('x') as f:json.dump(j,f,indent=2);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('sources','selected','work'):p.add_argument(k,type=Path)
    a=p.parse_args();run(a.sources,a.selected,a.work)
