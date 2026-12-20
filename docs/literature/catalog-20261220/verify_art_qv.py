# SPDX-License-Identifier: GPL-3.0-or-later
"""Check all four P247 quality summaries against original Supplementary Tables 1 and 2."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import statistics
import subprocess
import tarfile
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

URL = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM4_ESM.xlsx'
XLSX = '9d3c08f3589078bf862fc7c7d1ab894de3f9f15c15df9c71e476a8fd2a0728d8'
ARCHIVE = 'fd0e8ab023d8173c1cacf7627f07f7cacc62bcea5a2ab5f171d096bcc090312f'
ROWS = {'loo_illumina': 5, 'loo_sim': 6, 'full_illumina': 15, 'full_sim': 16}


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def workbook(data):
    if hashlib.sha256(data).hexdigest() != XLSX:
        raise ValueError('Restore P247 Supplementary Tables 1 and 2.')
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        strings = [''.join(el.itertext()) for el in ET.fromstring(z.read('xl/sharedStrings.xml'))]

        def sheet(n):
            xml = ET.fromstring(z.read(f'xl/worksheets/sheet{n}.xml'))
            result = {}
            for row in xml.findall('.//{*}row'):
                line = {}
                for c in row.findall('{*}c'):
                    value = c.findtext('{*}v')
                    if value is not None:
                        key = c.attrib['r'].rstrip('0123456789')
                        line[key] = strings[int(value)] if c.get('t') == 's' else value
                result[int(row.attrib['r'])] = line
            return result

        loci = {row['D'] for row in sheet(1).values() if row.get('F') == 'CMRG'}
        assert len(loci) == 256
        return loci, sheet(2)


def calculate(payload, loci):
    with gzip.open(io.BytesIO(payload), 'rt', encoding='utf8') as f:
        rows = csv.DictReader((s for s in f if not s.startswith('#')), delimiter='\t')
        selected = [r for r in rows if r['query_type'] == 'hap' and r['locus'] in loci]
    values = []
    unbounded = []
    for r in selected:
        if r['qv'] == 'NA':
            continue
        q = float(r['qv'])
        assert q >= 0
        unbounded.append(q)
        values.append(max(40, -10 * math.log10(0.5 / float(r['size']))) if math.isinf(q) else q)
    cutoffs = (17, 23, 33, 43)
    counts = [sum(q < k for q in unbounded) for k in cutoffs]
    a, b, c, d = counts
    return dict(samples=len({r['sample'] for r in selected}), cmrg_loci=len(loci),
                haplotypes=len(values), unavailable_haplotypes=len(selected)-len(values),
                infinite_qv=unbounded.count(math.inf), mean_qv=statistics.fmean(values),
                median_qv=statistics.median(values), lt17=a, from17_lt23=b-a, from23_lt33=c-b,
                from33_lt43=d-c, ge43=len(values)-d, ge33=len(values)-c)


def matches_printed(value, cell):
    # The authors report different decimal places in different worksheet cells.
    # Compare at the precision actually stored, and independently verify unrounded values above.
    places = -Decimal(cell).as_tuple().exponent
    assert places >= 6
    return abs(value - float(cell)) <= 0.5 * 10**(-places) + 1e-12


def compare(paths, folder, loci, reported):
    results = {}
    with tarfile.open(paths['benchmark'], 'r:gz') as tar:
        for label, row in ROWS.items():
            member = 'locityper-benchmarking/QV/' + label + '.csv.gz'
            payload = tar.extractfile(member).read()
            table = folder / (label + '.csv.gz')
            table.write_bytes(payload)
            expected = calculate(payload, loci)
            out = folder / label
            subprocess.run([paths['java'], '-jar', paths['jar'], 'art-illumina', 'qv', '--table', table,
                            '--out', out, '--no-log', '--no-config'], check=True, cwd=folder,
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, timeout=180)
            assert json.loads((out / 'analysis-status.json').read_bytes()) == dict(status='completed', exit_code=0)
            with (out / 'summary.tsv').open(encoding='utf8') as f:
                actual, = csv.DictReader(f, delimiter='\t')
            assert actual['panel'] == label.split('_')[0]
            assert all(math.isclose(float(actual[k]), v, rel_tol=0.0, abs_tol=1e-11)
                       for k, v in expected.items()), (expected, actual)
            sheet = reported[row]
            for k, col in zip(('samples', 'haplotypes', 'mean_qv', 'median_qv', 'ge43', 'from33_lt43',
                               'from23_lt33', 'from17_lt23', 'lt17'), 'CDEFGILNP'):
                if k in ('mean_qv', 'median_qv'):
                    assert matches_printed(float(actual[k]), sheet[col]), (label, k, actual[k], sheet[col])
                else:
                    assert int(actual[k]) == Decimal(sheet[col]), (label, k, actual[k], sheet[col])
            for k, col in zip(('ge43', 'from33_lt43', 'ge33', 'from23_lt33', 'from17_lt23', 'lt17'), 'HJKMOQ'):
                frac = float(actual['frac_' + k])
                assert abs(frac - expected[k] / expected['haplotypes']) < 1e-15
                assert matches_printed(100 * frac, sheet[col]), (label, k, frac, sheet[col])
            results[label] = dict(member=member, member_sha256=sha(table), supplementary_row=row,
                                  summary_sha256=sha(out / 'summary.tsv'), table_match=True, **expected)
    return results


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('java', 'jar', 'benchmark', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--supplement', type=Path, help='Supply the original workbook to run offline.')
    args = parser.parse_args()
    if args.out.exists():
        parser.error('Use a new report file.')
    paths = {k: getattr(args, k).resolve(strict=True) for k in ('java', 'jar', 'benchmark')}
    paths['verifier'] = Path(__file__).resolve(strict=True)
    before = {k: sha(v) for k, v in paths.items()}
    if before['benchmark'] != ARCHIVE:
        parser.error('Supply locityper-benchmarking.tar.gz from Zenodo 15879519.')
    if args.supplement:
        data = args.supplement.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=90) as response:
            data = response.read(80577)
    loci, reported = workbook(data)
    with tempfile.TemporaryDirectory(prefix='p247-qv-') as tmp:
        cases = compare(paths, Path(tmp).resolve(), loci, reported)
    assert before == {k: sha(v) for k, v in paths.items()}
    with args.out.open('x', encoding='utf8', newline='\n') as target:
        json.dump(dict(status='verified', inputs=before, supplement=XLSX, cases=cases),
                  target, indent=2, sort_keys=True)
        target.write('\n')
