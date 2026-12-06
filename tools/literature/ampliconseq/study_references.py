"""Recover public original sequencing and reference material into owner-selected private storage."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import md5,sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from urllib.request import urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original
from study_tables import RUNS

UCSC='https://hgdownload.soe.ucsc.edu/goldenPath/'
GCS='gs://fhs-data/joehanes/omicsmatic/references/ampliconseq/rodent-reference-v1/'
SHARED={'mm39.fa.gz':UCSC+'mm39/bigZips/mm39.fa.gz',
        'mm39-bigZips-md5.txt':UCSC+'mm39/bigZips/md5sum.txt',
        'mm10ToMm39.over.chain.gz':UCSC+'mm10/liftOver/mm10ToMm39.over.chain.gz',
        'ncbiRefSeqCurated.txt.gz':UCSC+'mm39/database/ncbiRefSeqCurated.txt.gz',
        'ncbiRefSeqCurated.sql':UCSC+'mm39/database/ncbiRefSeqCurated.sql'}
S3='https://pmc-oa-opendata.s3.amazonaws.com/'
P56='41586_2025_9762_';P165='41588_2026_2673_'
PRIVATE={name:S3+pmc+'/'+name.split('-',1)[-1] for name,pmc in
    [('P056-'+P56+'MOESM'+i+'_ESM.'+ext,'PMC12804087.1') for i,ext in [('3','zip'),('11','xlsx'),('16','xlsx')]]+
    [('P165-'+P165+'MOESM4_ESM.xlsx','PMC13447109.1')]}
PRIVATE['P056-supp.pdf']=S3+'PMC12804087.1/'+P56+'MOESM1_ESM.pdf'
FIELDS='run_accession,sample_accession,experiment_alias,sample_alias,experiment_title,library_strategy,library_layout,fastq_ftp,fastq_bytes,fastq_md5,read_count'
for study,proj in [('P056','PRJNA1327837'),('P165','PRJNA1366784')]:
    PRIVATE[study+'-runs.tsv']='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+proj+'&result=read_run&fields='+FIELDS+'&format=tsv&limit=0'


def digest(path, alg=sha256):
    h=alg()
    with path.open('rb') as fp:
        for chunk in iter(lambda:fp.read(1048576),b''):h.update(chunk)
    return h.hexdigest()


def info(folder,name,source):
    f=folder/name
    return dict(name=name,source=source,bytes=f.stat().st_size,sha256=digest(f))


def check(path,record):
    assert path.stat().st_size==record['bytes'] and digest(path)==record['sha256'],path.name


def restore_one(folder,record):
    path=folder/record['name']
    if path.exists():
        check(path,record);return
    partial=path.with_name(path.name+'.partial')
    if 'uri' in record:
        subprocess.run(['gcloud','storage','cp',record['uri']+'#'+record['generation'],str(partial)],check=True)
    else:
        for src in [record['source']]+record.get('alternate_sources',[]):
            try:
                with urlopen(src,timeout=120) as stream,partial.open('wb') as fp:
                    shutil.copyfileobj(stream,fp,length=1048576)
                check(partial,record)
                break
            except OSError:
                if src==([record['source']]+record.get('alternate_sources',[]))[-1]:raise
    check(partial,record);partial.rename(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--refs',type=Path,required=True);p.add_argument('--reads',type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--archive',type=Path);mode.add_argument('--restore',type=Path)
    a=p.parse_args()
    for d in [a.refs,a.reads]:d.mkdir(mode=0o700,parents=True,exist_ok=True)
    if a.restore:
        doc=json.loads(a.restore.read_bytes())
        for row in doc['objects']+doc['publisher_sources']:
            restore_one(a.refs,row)
        for row in doc['read_mates']:
            restore_one(a.reads,row)
        return
    assert '41ace1b7157b98b393746aef5d1287a8  mm39.fa.gz' in (a.refs/'mm39-bigZips-md5.txt').read_text()
    assert digest(a.refs/'mm39.fa.gz',md5)=='41ace1b7157b98b393746aef5d1287a8'
    def mirror(item):
        n,src=item
        return mirror_original(a.refs/n,n,info(a.refs,n,src),GCS)
    with ThreadPoolExecutor(3) as pool: objects=list(pool.map(mirror,SHARED.items()))
    inputs=[info(a.refs,n,src) for n,src in PRIVATE.items()]
    mates=[]
    for pid in RUNS:
        with (a.refs/(pid+'-runs.tsv')).open() as fp:
            rows=[r for r in csv.DictReader(fp,delimiter='\t') if r['run_accession'] in RUNS[pid]]
        assert len(rows)==len(RUNS[pid])
        for row in rows:
            for u,h,n in zip(row['fastq_ftp'].split(';'),row['fastq_md5'].split(';'),row['fastq_bytes'].split(';')):
                file=a.reads/Path(u).name
                assert file.stat().st_size==int(n) and digest(file,md5)==h
                mates.append(dict(**info(a.reads,file.name,'https://'+u),alternate_sources=['ftp://'+u],ena_md5=h,study=pid))
    doc=dict(status='PASS',schema_version=1,objects=objects,gcs_bytes=sum(x['bytes'] for x in objects),
             publisher_sources=inputs,read_mates=mates,
             retention='Only the five unmodified reference genome, chain, checksum and curated transcript objects were archived in GCS. Published study workbooks, public ENA originals, and newly derived records remain in private storage.')
    with a.archive.open('x') as fp:fp.write(json.dumps(doc,indent=2)+'\n')


if __name__=='__main__': main()
