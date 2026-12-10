"""Preserve the unmodified public C11 source and sample metadata; regenerate its missing index as needed."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json,subprocess,zipfile,shutil

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def archive(stage):
    run='ERR9995653';root=stage/'strand-bam'
    record=next(r for r in json.loads((stage/'PRJEB55012.json').read_bytes()) if r['run_accession']==run)
    meta=root/(run+'.metadata.json');meta.write_text(json.dumps(record,sort_keys=True,indent=2)+'\n')
    bam=root/(run+'.bam');xml=stage/'strand'/(run+'.sample.xml')
    with bam.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==record['submitted_md5'].split(';')[0]
    files=[bam,xml,meta];members={p.name:{'bytes':p.stat().st_size,'sha256':sha(p)} for p in files}
    bundle=root/'c11-source.zip'
    with zipfile.ZipFile(bundle,'w') as z:
        for p in files:
            i=zipfile.ZipInfo(p.name,date_time=(1980,1,1,0,0,0));i.create_system=3;i.external_attr=0o100644<<16
            i.compress_type=zipfile.ZIP_STORED if p==bam else zipfile.ZIP_DEFLATED
            with p.open('rb') as f,z.open(i,'w') as out:shutil.copyfileobj(f,out,1024*1024)
    uri='gs://fhs-data/joehanes/omicsmatic/references/biobambam2/scnova-c11-err9995653-v1/source-inputs.zip'
    subprocess.run(['gcloud','storage','cp','--no-clobber',bundle,uri],check=True)
    obj=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',uri,'--format=json']))
    pinned=uri+'#'+str(obj['generation']);copy=root/'readback.zip'
    subprocess.run(['gcloud','storage','cp',pinned,copy],check=True)
    assert copy.stat().st_size==bundle.stat().st_size==int(obj['size']) and sha(copy)==sha(bundle)
    with zipfile.ZipFile(copy) as z:
        assert sorted(z.namelist())==sorted(members)
        for n,m in members.items():
            with z.open(n) as f:assert hashlib.file_digest(f,'sha256').hexdigest()==m['sha256'] and z.getinfo(n).file_size==m['bytes']
    q=dict(status='PASS',utc=datetime.now(timezone.utc).isoformat(),exact_object=pinned,bytes=copy.stat().st_size,sha256=sha(copy),crc32c=obj['crc32c_hash'],verified_members=members,complete_generation_readback=True,
           submitted_ena=record,scope='Original public C11 single-cell Strand-seq cell-line BAM and public metadata, separate from controlled P082 patients. No newly calculated human read-level/participant result is bundled.',
           original_BAI='The linked ENA index endpoint returned an empty HTML directory. Recreate the index from the MD5-verified original BAM with samtools index ERR9995653.bam. The rebuilt index has distinct bytes from the unpublished original index endpoint and is not included in this bundle.',
           restore=['gcloud','storage','cp',pinned,'c11-source.zip'],unpack=['python3','-m','zipfile','-e','c11-source.zip','.'])
    (stage/'STUDY-STRANDSEQ-REFERENCES.json').write_text(json.dumps(q,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args();archive(a.stage.resolve())
