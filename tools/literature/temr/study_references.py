"""Archive the unmodified study supplement and exact public PAGE source records, with complete generation readback."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZIP_STORED,ZipFile,ZipInfo
from study_page_metadata import PREFIX,BASE,TRAITS,RAW
from study_compare import WORKBOOK_SHA

URI='gs://fhs-data/joehanes/omicsmatic/references/temr/P177-study-v1/publisher-and-page.zip'
PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC11739928.1/'
def digest(b):return hashlib.sha256(b).hexdigest()


def run(source,out):
    members={'mmc2.xlsx':PMC+'mmc2.xlsx','mmc1.pdf':PMC+'mmc1.pdf'}
    for a in TRAITS:
        members[a+'-study.json']=PREFIX+a;members[a+'-ancestries.json']=PREFIX+a+'/ancestries'
    for a,f in RAW.items():members[a+'-prefix.bin']=BASE+a+'/'+f
    pins={'mmc2.xlsx':WORKBOOK_SHA,'mmc1.pdf':'b4dec1dd436f22b0f0e4423c9a0ee1350359403ef1190c75a1456b4b67a20216'}
    zfile=out/'publisher-and-page.zip';rec={}
    with ZipFile(zfile,'x') as z:
        for name,url in sorted(members.items()):
            raw=(source/name).read_bytes();h=digest(raw)
            if name in pins and pins[name]!=h:raise ValueError('Incorrect publisher source')
            e=ZipInfo(name);e.create_system=3;e.external_attr=0o100644<<16;e.compress_type=ZIP_STORED
            z.writestr(e,raw);rec[name]={'source':url,'bytes':len(raw),'sha256':h}
            if name.endswith('.bin'):rec[name]['HTTP_Range']='bytes=0-65535'
    actual=zfile.read_bytes()
    put=subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(zfile),URI],capture_output=True,text=True)
    if put.returncode and '412' not in put.stderr:raise RuntimeError(put.stderr)
    meta=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',URI,'--format=json']))
    exact=URI+'#'+str(meta['generation']);download=subprocess.check_output(['gcloud','storage','cat',exact])
    if actual!=download or len(actual)!=int(meta['size']):raise ValueError('Readback mismatch')
    result={'status':'PASS','paper':'P177','doi':'10.1016/j.ajhg.2024.11.006','resource':'Unmodified public supplements, GWAS accession metadata and original compressed prefixes',
        'object':exact,'generation':str(meta['generation']),'bytes':len(actual),'sha256':digest(actual),'crc32c':meta['crc32c_hash'],
        'complete_exact_generation_readback':True,'members':rec,'restore':['gcloud','storage','cp',exact,zfile.name],
        'unpack':['python3','-m','zipfile','-e',zfile.name,'restored']}
    with (out/'STUDY-REFERENCES.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('sources',type=Path);p.add_argument('work',type=Path)
    a=p.parse_args();run(a.sources,a.work)
