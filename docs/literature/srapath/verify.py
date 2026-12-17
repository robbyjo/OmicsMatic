"""Check R046 public metadata. Never open a reported data location."""
import argparse
import csv
import hashlib
import io
import json
import subprocess
import tempfile
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

pos='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id='+','.join(str(i)for i in range(5778643,5778652))
neg='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&retmode=json&term=SRR9827631%5BACCN%5D'
ena='https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=study_alias%3D%22GSE116222%22&fields=run_accession,study_accession,secondary_study_accession,experiment_accession,tax_id&format=tsv'
negative=pos.split('id=')[0]+'id=8689775'

PINS = {
    'files': 'e93736a3348f86b73db5cfb3de49d9b53f44d816f05bbf4265f74bee8e118c6a',
    'index': 'e1a035eb7ded64a4ba291973a063f1ae9c6d19a055e954c0ef5ffcb898923169',
    'locations': '7a0f7dcca1870a9ba1d846b0435ab241fce095f72df93768d5dbee99ae64a89f'
}


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def canonical(lines):
    return digest(('\n'.join(sorted(lines)) + '\n').encode())


def read_table(path):
    with path.open(encoding='utf8') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def verify(a, scratch):
    paths = {}
    for name, url in [('study.xml', pos), ('index.tsv', ena), ('control.xml', negative)]:
        p = a.source / name
        if not p.exists():
            p = scratch / name
            with urllib.request.urlopen(url, timeout=60) as reply:
                data = reply.read(1_000_001)
                assert len(data) <= 1_000_000
                p.write_bytes(data)
            time.sleep(0.4)
        paths[name] = p.resolve()
    cohort = read_table(paths['index.tsv'])
    assert canonical(paths['index.tsv'].read_text().splitlines()[1:]) == PINS['index']
    pairs = {row['run_accession']: row['experiment_accession'] for row in cohort
             if row['tax_id'] == '9606' and row['study_accession'] == 'PRJNA477814'}
    assert len(pairs) == len(cohort) == 9
    expected = {}
    rows = []
    for run in ET.parse(paths['study.xml']).findall('.//RUN_SET/RUN'):
        rid = run.attrib['accession']
        exp = run.find('EXPERIMENT_REF').attrib['accession']
        assert pairs[rid] == exp
        files = [f for f in run.findall('SRAFiles/SRAFile') if f.attrib['filename'].endswith('.bam')]
        assert len(files) == 1
        f = files[0]
        rows.append('\t'.join([rid, exp] + [f.attrib[k] for k in
                    ('filename', 'semantic_name', 'supertype', 'size', 'md5')]))
        urls = {v.attrib['url'] for v in f.findall('Alternatives')
                if v.get('access_type') == 'anonymous' and v.get('org') == 'AWS'}
        assert len(urls) == 1 and rid not in expected
        expected[rid] = urls.pop()
    assert canonical(rows) == PINS['files']
    negatives = ET.parse(paths['control.xml']).findall('.//RUN_SET/RUN')
    assert len(negatives) == 16 and any(r.get('accession') == 'SRR9827631' for r in negatives)
    for run in negatives:
        names = [f.get('filename') for f in run.findall('SRAFiles/SRAFile') if f.get('supertype') == 'Original']
        assert len(names) == 4 and all(n.endswith('.fastq.gz') for n in names)

    def invoke(key, dest, status, *args):
        target = scratch / dest
        cmd = [a.java, '-jar', a.jar.resolve(), 'srapath', 'locate', '--input', paths[key],
               '--out', target, *args, '--no-config', '--no-log']
        r = subprocess.run(cmd, cwd=scratch, capture_output=True, timeout=90)
        assert r.returncode == status, (dest, r.returncode, r.stderr[:160])
        meta = json.loads((target / 'analysis-status.json').read_text())
        assert meta['exit_code'] == status and (target / 'locations.tsv').exists() == (status == 0)
        return target

    src = invoke('study.xml', 'study', 0)
    results = read_table(src / 'locations.tsv')
    assert len(results) == 9 and {r['run']: r['url'] for r in results} == expected
    assert canonical((src / 'locations.tsv').read_text().splitlines()[1:]) == PINS['locations']
    control = invoke('control.xml', 'negative', 3)
    assert b'SKIP3' in (control / 'WARNINGS.md').read_bytes()
    partial = invoke('study.xml', 'partial', 0, '--runs', 'SRR7420408,SRR9827631,SRR7420400')
    assert [r['state'] for r in read_table(partial / 'runs.tsv')] == ['listed', 'run-absent', 'listed']
    assert [r['run'] for r in read_table(partial / 'locations.tsv')] == ['SRR7420408', 'SRR7420400']
    bad = invoke('study.xml', 'duplicate', 2, '--runs', 'SRR7420408,SRR7420408')
    assert b'FAIL2' in (bad / 'WARNINGS.md').read_bytes()
    return dict(jar_sha256=digest(a.jar.read_bytes()), matches=len(results),
                negative_runs=len(negatives), partial_locations=2, canonical_sha256=PINS,
                sources=dict(study=pos, control=negative, index=ena),
                scope='R046 public human series. No run history, read data or file availability test.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Validation requires Python assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('source', 'java', 'jar', 'out'):
        parser.add_argument('--' + key, type=Path, required=True)
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        record = verify(options, Path(folder))
    with options.out.open('x', encoding='utf8') as stream:
        json.dump(record, stream, indent=2)
        stream.write('\n')
