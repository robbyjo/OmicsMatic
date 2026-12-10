"""Archive the authenticated P056 mouse capture run plus its matching chr18 QC reference."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

URI='gs://fhs-data/joehanes/omicsmatic/references/biobambam2/p056-err3524874-v1/source-inputs.zip'
RUN='ERR3524874'
SAMPLE='SAMEA4689637'
def hashfile(path, alg='sha256'):
    with path.open('rb') as file:return hashlib.file_digest(file,alg).hexdigest()

def archive(stage):
    ena=next(r for r in json.loads((stage/'ena.json').read_bytes()) if r['run_accession']==RUN)
    meta=stage/(RUN+'.metadata.json')
    meta.write_text(json.dumps(ena,sort_keys=True,indent=2)+'\n')
    filed=[stage/(RUN+'.cram'),stage/(RUN+'.cram.crai'),stage/'reference.fa',stage/(SAMPLE+'.xml'),meta]
    for f,size,md5 in zip(filed,ena['submitted_bytes'].split(';'),ena['submitted_md5'].split(';')):
        assert f.stat().st_size==int(size) and hashfile(f,'md5')==md5
    assert hashfile(filed[2])=='f00c081087e5580ebc0a990d304c6da4231b78dfd7afed29a2f9cfbade4cb724'
    pin=stage/'source-inputs.zip'
    members={}
    with zipfile.ZipFile(pin,'w',allowZip64=True) as z:
        for path in filed:
            info=zipfile.ZipInfo(path.name,date_time=(1980,1,1,0,0,0))
            info.create_system=3;info.external_attr=0o100644<<16
            info.compress_type=zipfile.ZIP_STORED if path.suffix in ('.cram','.crai') else zipfile.ZIP_DEFLATED
            with path.open('rb') as infile,z.open(info,'w',force_zip64=True) as target:shutil.copyfileobj(infile,target,8*1024*1024)
            members[path.name]=dict(bytes=path.stat().st_size,sha256=hashfile(path))
    subprocess.run(['gcloud','storage','cp','--no-clobber',str(pin),URI],check=True)
    meta=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',URI,'--format=json']))
    exact=URI+'#'+str(meta['generation']);restored=stage/'readback.zip'
    subprocess.run(['gcloud','storage','cp',exact,restored],check=True)
    size=pin.stat().st_size;sha=hashfile(pin)
    assert int(meta['size'])==size==restored.stat().st_size and hashfile(restored)==sha
    with zipfile.ZipFile(restored) as z:
        assert sorted(z.namelist())==sorted(members)
        for name,m in members.items():
            assert z.getinfo(name).file_size==m['bytes']
            with z.open(name) as f:assert hashlib.file_digest(f,'sha256').hexdigest()==m['sha256']
    return dict(status='PASS',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),exact_object=exact,bytes=size,sha256=sha,crc32c=meta['crc32c_hash'],
                complete_generation_readback=True,verified_members=members,submitted_ena=ena,
                sources={'ENA_run':'https://www.ebi.ac.uk/ena/browser/view/'+RUN,
                         'source_metadata':'https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+RUN+'&result=read_run',
                         'sample_XML':'https://www.ebi.ac.uk/ena/browser/api/xml/'+SAMPLE,
                         'chr18_refget':'https://www.ebi.ac.uk/ena/cram/md5/46fda2f7e6dbf91bff91d6703e004afb',
                         'chr18_independent_reference':'https://hgdownload.soe.ucsc.edu/goldenPath/mm10/chromosomes/chr18.fa.gz'},
                reference_scope='Private reusable public mouse validation inputs. The original ENA CRAM includes all reference sequences used for alignment in its header; only the matching chr18 FASTA payload is bundled for the selected QC window.',
                restore=['gcloud','storage','cp',exact,'source-inputs.zip'],unpack=['python3','-m','zipfile','-e','source-inputs.zip','.'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args();s=a.stage.resolve()
    (s/'STUDY-REFERENCES.json').write_text(json.dumps(archive(s),indent=2)+'\n')
