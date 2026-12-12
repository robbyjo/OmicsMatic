"""Recover the six untreated discovery libraries, verify all counts against GEO file metadata,
and retain the twelve new assets alongside the six generation-pinned prior references.
"""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
import shutil
import subprocess
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

SERIES = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292137/'
IDS = tuple('GSM' + str(i) for i in range(8850983, 8850989))
GROUPS = dict(zip(IDS, ['2m_5xFAD'] * 2 + ['3m_WT'] * 2 + ['3m_5xFAD'] * 2))
TYPES = ('barcodes.tsv.gz', 'features.tsv.gz', 'matrix.mtx.gz')


def hash_file(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def fetch(url, headers=None):
    return urllib.request.urlopen(urllib.request.Request(url, headers=headers or {}), timeout=240)


def cloud_url(uri):
    bucket, key = uri.removeprefix('gs://').split('/', 1)
    return 'https://storage.googleapis.com/storage/v1/b/' + bucket + '/o/' + urllib.parse.quote(key, safe='')


def cloud_read(url):
    token = subprocess.check_output(['gcloud', 'auth', 'print-access-token'], text=True).strip()
    return fetch(url, {'Authorization': 'Bearer ' + token})


def copy_stream(source, path):
    tmp = path.with_suffix(path.suffix + '.part')
    with source, tmp.open('wb') as dst:
        shutil.copyfileobj(source, dst, 1024 * 1024)
    tmp.replace(path)


def member_fields(record, tag):
    return [line.split(' = ', 1)[1] for line in record.splitlines() if line.startswith(tag + ' = ')]


def run(args):
    stage = args.study.resolve()
    assets = stage / 'assets'
    assets.mkdir(parents=True, exist_ok=True)
    raw = fetch(SERIES + 'soft/GSE292137_family.soft.gz').read()
    filist = fetch(SERIES + 'suppl/filelist.txt').read()
    size_lookup = {r['Name']: int(r['Size']) for r in csv.DictReader(io.StringIO(filist.decode()), delimiter='\t')}
    prior = {r['file']: r for r in json.loads(args.prior.read_bytes())['files']}
    queued = []
    records = gzip.decompress(raw).decode().split('^SAMPLE = ')[1:]
    for record in records:
        accession = record.splitlines()[0]
        if accession not in IDS:
            continue
        title = member_fields(record, '!Sample_title')[0]
        chars = member_fields(record, '!Sample_characteristics_ch1')
        if any(c.startswith('treatment:') for c in chars) or '4m_' in title:
            raise ValueError('Discovery sample scope mismatch')
        urls = [line.split(' = ', 1)[1].replace('ftp://', 'https://') for line in record.splitlines()
                if line.startswith('!Sample_supplementary_file_')]
        if len(urls) != 3 or any(sum(url.endswith(kind) for url in urls) != 1 for kind in TYPES):
            raise ValueError('Expected three distinct 10x input files per mouse')
        for url in urls:
            name = url.rsplit('/', 1)[1]
            queued.append(dict(accession=accession, title=title, group=GROUPS[accession], source=url,
                               filename=name, bytes=size_lookup[name]))
    if len(queued) != 18 or sorted({r['accession'] for r in queued}) != list(IDS):
        raise ValueError('Expected six discovery libraries and eighteen input files')

    def get(row):
        path = assets / row['filename']
        existing = prior.get(row['filename'])
        if existing:
            assert existing['complete_generation_readback'] and existing['source'] == row['source']
            with cloud_read(cloud_url(existing['uri']) + '?generation=' + str(existing['generation'])) as stream:
                meta = json.load(stream)
            assert str(meta['generation']) == str(existing['generation']) and int(meta['size']) == row['bytes']
            copy_stream(cloud_read(cloud_url(existing['uri']) + '?alt=media&generation=' + str(meta['generation'])), path)
        elif not path.exists() or path.stat().st_size != row['bytes']:
            copy_stream(fetch(row['source']), path)
        digest = hash_file(path)
        if path.stat().st_size != row['bytes'] or existing and digest != existing['sha256']:
            raise ValueError('Source size or previously retained checksum mismatch: ' + row['filename'])
        if existing:
            row.update(storage='prior_generation', generation=str(existing['generation']), crc32c=meta['crc32c'])
        else:
            row.update(storage='new_archive_member')
        row.update(sha256=digest)
        print(row['accession'], row['filename'], row['bytes'], flush=True)
        return row

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        records = sorted(pool.map(get, queued), key=lambda r: r['filename'])
    (stage / 'input-files.json').write_text(json.dumps(records, indent=2) + '\n')
    archive = stage / 'GSE292137-discovery-additional-four-mice.zip'
    add = [r for r in records if r['storage'] == 'new_archive_member']
    if len(prior) != 6 or len(add) != 12:
        raise ValueError('Expected six existing wild-type files and twelve new discovery files')
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_STORED) as z:
        for row in add:
            info = zipfile.ZipInfo(row['filename'], (1980, 1, 1, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            with (assets / row['filename']).open('rb') as src, z.open(info, 'w') as dst:
                shutil.copyfileobj(src, dst, 1024 * 1024)
    verify_archive(archive, add)
    uri = args.gcs_prefix.rstrip('/') + '/' + archive.name
    url = cloud_url(uri)
    try:
        with cloud_read(url) as f:
            meta = json.load(f)
    except urllib.error.HTTPError as exc:
        if exc.code != 404:
            raise
        subprocess.run(['gcloud', '--quiet', 'storage', 'cp', '--if-generation-match=0', str(archive), uri], check=True)
        with cloud_read(url) as f:
            meta = json.load(f)
    generation = str(meta['generation'])
    if int(meta['size']) != archive.stat().st_size:
        raise ValueError('Existing cloud generation has an unexpected size')
    restored = stage / ('readback-' + archive.name)
    copy_stream(cloud_read(url + '?alt=media&generation=' + generation), restored)
    digest = hash_file(archive)
    if digest != hash_file(restored):
        raise ValueError('Complete generation readback differs from local archive')
    verify_archive(restored, add)
    out = dict(study='P062', series='GSE292137', soft_url=SERIES + 'soft/GSE292137_family.soft.gz',
               soft_sha256=hashlib.sha256(raw).hexdigest(), filelist_url=SERIES + 'suppl/filelist.txt',
               filelist_sha256=hashlib.sha256(filist).hexdigest(), prior_generations_read_back=6,
               new_archive=dict(name=archive.name, generation=generation, bytes=archive.stat().st_size,
                                sha256=digest, crc32c=meta['crc32c'], complete_generation_readback=True,
                                member_count=len(add), readback_member_sha256_verified=True),
               libraries=6, files=records, original_processed_bytes=sum(x['bytes'] for x in records))
    (stage / 'references.json').write_text(json.dumps(out, indent=2) + '\n')
    (stage / 'restore-private.json').write_text(json.dumps(dict(new_object=uri + '#' + generation,
        prior_objects=[r['uri'] + '#' + str(r['generation']) for r in prior.values()]), indent=2) + '\n')
    print('Verified all 18 files across seven pinned generations', flush=True)


def verify_archive(path, records):
    with zipfile.ZipFile(path) as z:
        if sorted(z.namelist()) != sorted(r['filename'] for r in records):
            raise ValueError('Unexpected archive roster')
        for row in records:
            info = z.getinfo(row['filename'])
            with z.open(info) as member:
                if info.file_size != row['bytes'] or hashlib.file_digest(member, 'sha256').hexdigest() != row['sha256']:
                    raise ValueError('Archive member verification failed: ' + info.filename)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--study', type=Path, required=True)
    cli.add_argument('--prior', type=Path, required=True)
    cli.add_argument('--gcs-prefix', required=True)
    run(cli.parse_args())
