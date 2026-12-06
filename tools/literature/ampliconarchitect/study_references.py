"""Restore the published human tumour inputs and archive the reusable public references."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

GCS = 'gs://fhs-data/joehanes/omicsmatic/references/ampliconarchitect/paper-inputs-v1/'
PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/'
UCSC = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/'
ARCHIVE = 'https://ampliconrepository.org/api/v1/projects/6784325a381889591999656e/download/'
COMMIT = 'ff4d27a3d5f78dae7ffa6587943a315dce12d6fe'
GH = 'https://raw.githubusercontent.com/RyulKim-Inocras/breast_cancer/'+COMMIT+'/'
REFS = {
    'P011-main.pdf':PMC+'PMC13645644.1/PMC13645644.1.pdf',
    'hg38.chrom.sizes':UCSC+'bigZips/hg38.chrom.sizes',
    'hg38-rmsk.txt.gz':UCSC+'database/rmsk.txt.gz',
}
P42 = ('gs://fhs-data/joehanes/omicsmatic/references/gistic/paper-results-v1/P042-main.pdf','1796550997208112')
PRIVATE = {
    'Pediatric-2025.tar.gz':ARCHIVE,
    'P042-df_ecdna.tsv':GH+'Example_data/df_ecdna.tsv',
    'P042-df_focal.tsv':GH+'Example_data/df_focal.tsv',
    'P042-focal_amplifications.R':GH+'Figure_4/focal_amplifications.R',
    'P042-sup':PMC+'PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx',
    'P042-supp.docx':PMC+'PMC12851938.1/41586_2025_9812_MOESM1_ESM.docx',
}


def sha(path):
    with path.open('rb') as fh:
        h=sha256()
        for chunk in iter(lambda:fh.read(4*1024*1024),b''):
            h.update(chunk)
        return h.hexdigest()


def original(path, name, url):
    return dict(name=name, source=url, bytes=path.stat().st_size, sha256=sha(path))


def check(path, row):
    if path.stat().st_size!=row['bytes'] or sha(path)!=row['sha256']:
        raise ValueError('Original source bytes differ for '+row['name'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refs', type=Path, required=True)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--restore', type=Path)
    group.add_argument('--archive', type=Path)
    a=parser.parse_args()
    a.refs.mkdir(exist_ok=True, parents=True, mode=0o700)
    if a.restore:
        manifest=json.loads(a.restore.read_bytes())
        for row in manifest['objects']+manifest['publisher_sources']:
            path=a.refs/row['name']
            if not path.exists():
                part=path.with_name(path.name+'.partial')
                if 'uri' in row:
                    subprocess.run(['gcloud','storage','cp',row['uri']+'#'+row['generation'],str(part)],check=True)
                else:
                    with urlopen(Request(row['source'],headers={'User-Agent':'OmicsMatic study validation'}),timeout=180) as response, part.open('xb') as out:
                        for block in iter(lambda:response.read(4*1024*1024),b''):
                            out.write(block)
                check(part,row)
                part.rename(path)
            check(path,row)
        return
    def preserve(item):
        name,url=item
        return mirror_original(a.refs/name,name,original(a.refs/name,name,url),GCS)
    with ThreadPoolExecutor(max_workers=3) as pool:
        objects=list(pool.map(preserve, REFS.items()))
    uri,generation=P42
    name='P042-main.pdf'
    row=original(a.refs/name,name,PMC+'PMC12851938.1/PMC12851938.1.pdf')
    received=subprocess.check_output(['gcloud','storage','cat',uri+'#'+generation])
    assert len(received)==row['bytes'] and sha256(received).hexdigest()==row['sha256']
    objects.append(dict(**row,uri=uri,generation=generation,full_generation_readback_verified=True,reused=True,
                        restore=['gcloud','storage','cp',uri+'#'+generation,name]))
    sources=[original(a.refs/name,name,url) for name,url in PRIVATE.items()]
    assert sources[0]['sha256']=='83019639aaafcf552b6ba430f720b54fb4c2558ffcbc6372ca0f4d3c9abfc2e2'
    result=dict(schema_version=1,status='PASS',objects=objects,gcs_bytes=sum(x['bytes'] for x in objects),
                publisher_sources=sources,pediatric_project_id='6784325a381889591999656e',
                pediatric_release_date='2025-01-21',pediatric_classifier_version='1.1.3',
                pediatric_source='Original study repository; retained in private analysis storage.',
                P011_paper_license='CC BY-NC-ND 4.0, unmodified paper credited to Billing et al.',
                breast_cancer_analysis_commit=COMMIT)
    with a.archive.open('x') as out:
        out.write(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
