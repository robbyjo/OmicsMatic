"""Archive the exact genome-wide platelet/T2D source rows selected by study_page_check.py."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZIP_STORED,ZipFile,ZipInfo

URI='gs://fhs-data/joehanes/omicsmatic/references/temr/P177-PAGE-trait-check-v1/selected-summaries.zip'
def sha256(data):return hashlib.sha256(data).hexdigest()


def run(stage):
    report=json.loads((stage/'STUDY-PAGE-COMPARISON.json').read_bytes())
    bundle=stage/'selected-summaries.zip';members={}
    with ZipFile(bundle,'x') as z:
        for n,h in sorted(report['selected_source_members_sha256'].items()):
            b=(stage/'page-selected'/n).read_bytes()
            if sha256(b)!=h:raise ValueError('Changed extracted source '+n)
            e=ZipInfo(n);e.create_system=3;e.external_attr=0o100644<<16;e.compress_type=ZIP_STORED;z.writestr(e,b)
            members[n]={'bytes':len(b),'sha256':h}
    data=bundle.read_bytes()
    cp=subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(bundle),URI],capture_output=True,text=True)
    if cp.returncode and '412' not in cp.stderr:raise RuntimeError(cp.stderr)
    m=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',URI,'--format=json']))
    exact=URI+'#'+str(m['generation'])
    if subprocess.check_output(['gcloud','storage','cat',exact])!=data or int(m['size'])!=len(data):raise ValueError('Full readback failed')
    j={'status':'PASS','scope':'Original multi-ancestry PAGE GWAS summary rows, no individual observations or derived estimates.',
        'source_files':report['reference_sources'],'selection':'Original header and rows for valid platelet beta/SE with P<5e-8; all keyed matching original diabetes summary rows in raw order.',
        'object':exact,'generation':str(m['generation']),'bytes':len(data),'sha256':sha256(data),'crc32c':m['crc32c_hash'],
        'members':members,'complete_exact_generation_readback':True,'restore':['gcloud','storage','cp',exact,bundle.name],
        'unpack':['python3','-m','zipfile','-e',bundle.name,'restored']}
    with (stage/'STUDY-PAGE-REFERENCES.json').open('x') as f:json.dump(j,f,indent=2);f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stage',type=Path);run(p.parse_args().stage)
