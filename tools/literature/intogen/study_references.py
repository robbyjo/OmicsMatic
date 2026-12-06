"""Store and restore unmodified public IntOGen catalogs at immutable GCS generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = 'gs://fhs-data/joehanes/omicsmatic/references/intogen/papers-v1/'
PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/'
WORKBOOK = PMC+'PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx'
EXISTING = {
    'P042-main.pdf': ('gistic/paper-results-v1/P042-main.pdf', '1796550997208112',
                      '03e7ac21091bd18621cc0c3efef8eb4b85787fc9a3b8ed9f9cc1b3b8a3540d3b', 41214291,
                      PMC+'PMC12851938.1/PMC12851938.1.pdf'),
    'P169-figure4.txt': ('omnipath/P169/oncoenrichr-1.4.2/41588_2024_1900_MOESM7_ESM.txt', '1796541100901138',
                         'ead10881d28842330ab264161fc5ad4433df91cea8e2fef1362d490f5aa9cf2d', 11442,
                         PMC+'PMC11525171.1/41588_2024_1900_MOESM7_ESM.txt')}


def check(path, info):
    if path.stat().st_size != info['bytes'] or sha256(path.read_bytes()).hexdigest() != info['sha256']:
        raise ValueError('Wrong reference bytes: '+path.name)


def archive(directory):
    urls = {f'IntOGen-{kind}-{date}.zip': f'https://www.intogen.org/download?file=IntOGen-{kind}-{date}.zip'
            for kind in ['Drivers', 'Cohorts'] for date in ['20200201', '20230531', '20240920']}
    urls['legacy-IntOGen-Drivers-20200201.zip'] = 'https://www.intogen.org/legacy/download?file=IntOGen-Drivers-20200201.zip'

    def mirror(name):
        path = directory / name
        if not path.exists():
            urllib.request.urlretrieve(urls[name], path)
        row = dict(name=name, source=urls[name], bytes=path.stat().st_size, sha256=sha256(path.read_bytes()).hexdigest())
        return mirror_original(path, name, row, PREFIX)

    with ThreadPoolExecutor(max_workers=4) as pool:
        objects = list(pool.map(mirror, sorted(urls)))
    for name, (obj, generation, digest, size, source) in EXISTING.items():
        uri = 'gs://fhs-data/joehanes/omicsmatic/references/'+obj
        with subprocess.Popen(['gcloud','storage','cat',uri+'#'+generation], stdout=subprocess.PIPE) as process:
            hash_ = sha256()
            count = 0
            for block in iter(lambda: process.stdout.read(1048576), b''):
                count += len(block)
                hash_.update(block)
            if process.wait() or count != size or digest != hash_.hexdigest():
                raise ValueError('Failed existing-generation readback: '+name)
        objects.append(dict(name=name, source=source, uri=uri, generation=generation, bytes=size, sha256=digest,
                            full_generation_readback_verified=True, reused=True,
                            restore=['gcloud','storage','cp',uri+'#'+generation,name]))
    workbook = directory / 'P042-tables.xlsx'
    extra = dict(name=workbook.name, source=WORKBOOK, bytes=workbook.stat().st_size,
                 sha256='ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888',
                 sheet='ST11', scope='Publisher restore; full workbook also includes individual germline and clinical information.')
    check(workbook, extra)
    return dict(status='PASS', schema_version=1, objects=objects, gcs_bytes=sum(x['bytes'] for x in objects),
                publisher_only=[extra], legacy_cohorts_identity='The legacy and current February 2020 cohort ZIPs have the same SHA-256.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--references', type=Path, required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--archive', type=Path)
    g.add_argument('--restore', type=Path)
    args = p.parse_args()
    args.references.mkdir(exist_ok=True, parents=True)
    if args.archive:
        out = archive(args.references)
        with args.archive.open('x') as file:
            file.write(json.dumps(out, indent=2)+'\n')
    else:
        data = json.loads(args.restore.read_bytes())
        for item in data['objects'] + data['publisher_only']:
            dest = args.references / item['name']
            if not dest.exists():
                if 'generation' in item:
                    subprocess.run(['gcloud', 'storage', 'cp', item['uri']+'#'+item['generation'], str(dest)], check=True)
                else:
                    urllib.request.urlretrieve(item['source'], dest)
            check(dest, item)


if __name__ == '__main__':
    main()
