# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare separate qvalue 2.30.0 calls to a grouped Java run. Run with python -B."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tarfile

import aida

SOURCE = 'qvalue_2.30.0.tar.gz'
URL = 'https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.16/bioc/src/contrib/' + SOURCE
DIGEST = '04deeabb43f4f12815cbbe0891b8bfa36abfc82eb2d097b14a28e598585051b7'
CASES = {
    'default': '--fdr-level .05',
    'pi0': '--mode pi0',
    'bootstrap': '--mode pi0 --pi0-method bootstrap',
    'single': '--lambda .85 --lfdr-out false --fdr-level .05 --comparison lt',
    'pfdr': '--pi0 .9 --pfdr true --lfdr-out false',
    'truncated': '--mode truncp --lfdr-out false',
    'lfdr': '--mode lfdr --pi0 1',
    'grid': '--mode pi0 --lambda .1,.2,.30000000000000004,.4,.5,.6,.7000000000000001,.8,.9',
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def extract_source(archive, dest):
    require(hashlib.sha256(archive.read_bytes()).hexdigest() == DIGEST, 'Unexpected qvalue source')
    dest.mkdir()
    with tarfile.open(archive, 'r:gz') as bundle:
        for path in ['R/lfdr.R', 'R/pi0est.R', 'R/qvalue.R', 'data/hedenfalk.RData']:
            with bundle.extractfile('qvalue/' + path) as stream:
                (dest / Path(path).name).write_bytes(stream.read())


def synthetic_and_expression(args, source):
    script = 'load("hedenfalk.RData"); cat(sprintf("%.17g", hedenfalk$p), sep="\\n")'
    p = sp.check_output([args.rscript, '--vanilla', '-e', script], cwd=source, text=True)
    values = list(map(float, p.splitlines()))
    require(len(values) == 3170, 'Unexpected Hedenfalk data')
    # The sample of gene tests stays intact. The additional families test ties and boundaries.
    groups = [
        ('expression', 'Hedenfalk', 'all', values),
        ('test', 'X|Y', 'A', [None, 0, .01, .01, .03, .35, .4, .85, .91, .95, .99, 1]),
        ('test', 'X', 'Y|A', [.01, .09, .2, .85, .88, .92, .98, None]),
        ('test', 'X', 'A', [None, .00004, .0002, .01, .04, .09]),
        ('test', 'scalar', 'boundary', [.007500000000000001, .2, .3, .4, .5, .6, .7, .75, .8, .9]),
    ]
    return [(g, s, t, i+1, p[i]) for i in range(len(values)) for g, s, t, p in groups if i < len(p)]


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def compare(label, original, java, inputs, groups):
    counts = collections.Counter()
    errors = collections.defaultdict(float)
    families = []
    for name, fields, numbers in [
        ('families', ['family', 'n', 'status'], ['pi0', 'pi1']),
        ('rows', ['row', 'family'], ['qvalue', 'lfdr']),
        ('lambda', ['family'], ['lambda', 'pi0_lambda', 'pi0_smooth']),
    ]:
        r, j = (table(d / (name+'.tsv')) for d in (original, java))
        require(len(r) == len(j), f'{label} {name} length {len(r)} != {len(j)}')
        if name == 'rows':
            require(len(r) == len(inputs), 'Missing output rows')
        if name == 'families':
            require(len(r) == len(groups), 'Missing families')
        for i, (a, b) in enumerate(zip(r, j)):
            for key in fields:
                require(a[key] == b[key], f'{label} {name} {i} {key} {a} {b}')
            for key in numbers:
                expected, got = a[key], b[key]
                if expected in ('NA', 'NaN'):
                    require(got == expected, f'{label} {i} {key} {expected} != {got}')
                    counts[expected] += 1
                else:
                    diff = abs(float(expected)-float(got))
                    require(diff <= (1e-4 if key == 'lfdr' else 1e-6),
                            f'{label} {i} {key} {expected} != {got}')
                    errors[key] = max(errors[key], diff)
                    counts['finite'] += 1
            if name == 'families':
                key = (b['cell'], b['source'], b['selection'])
                require(groups[key] == int(a['family']), 'Family key mismatch')
                if a['status'] == 'FAILED':
                    require(a['diagnostic'] and b['diagnostic'], 'Missing diagnostic')
                families.append(dict(cell=key[0], source=key[1], selection=key[2], n=int(b['n']),
                                     pi1=b['pi1'], status=b['status'], java=b['diagnostic'], r=a['diagnostic']))
            elif name == 'rows':
                x = inputs[i]
                require(str(x[3]) == b['id'] and groups[x[:3]] == int(b['family']), 'Row mapping error')
                require(b['p'] == 'NA' if x[4] is None else float(b['p']) == x[4], 'Input P changed')
                if label in ('default', 'single') and a['qvalue'] not in ('NA', 'NaN'):
                    q = float(a['qvalue'])
                    selected = q < .05 if label == 'single' else q <= .05
                    require(b['significant'] == str(selected).upper(), 'Discovery mismatch')
                    counts['decisions'] += 1
                    counts['selected'] += int(selected)
                else:
                    require(b['significant'] == 'NA', 'Unexpected discovery')
    return dict(rows=len(inputs), families=len(families), failed=sum(f['status']=='FAILED' for f in families),
                counts=dict(counts), max_abs_error=dict(errors), comparisons=families)


def run(args, source, label, records):
    d = args.out/label
    d.mkdir()
    data, ref = d/'tests.tsv', d/'reference.tsv'
    groups = {}
    with data.open('x', encoding='utf8', newline='') as stream, ref.open('x', encoding='utf8') as p:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(('cell','source','selection','id','p'))
        print('family\tp', file=p)
        for x in records:
            index = groups.setdefault(x[:3], len(groups)+1)
            value = 'NA' if x[4] is None else x[4]
            writer.writerow((*x[:4], value))
            print(index, value, sep='\t', file=p)
    key = 'pi0' if label == 'AIDA' else label
    sp.run([args.rscript, '--vanilla', Path(__file__).with_name('oracle.R'), source, ref, d/'r', key],
           check=True, timeout=180)
    sp.run([args.java, '-jar', args.jar, 'qvalue', 'grouped', '--group-columns','cell,source,selection',
            '--input', data, '--id-column', 'id', '--on-error', 'report', '--out', d/'java',
            *CASES[key].split()], check=True, timeout=180)
    return compare(label, d/'r', d/'java', records, groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--java', default='java')
    parser.add_argument('--rscript', default='Rscript')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    archive, study = args.source/SOURCE, args.source/aida.FILE
    if (not all(p.is_file() for p in (archive, study, args.jar)) or
            not all(shutil.which(cmd) for cmd in (args.rscript, args.java))):
        print('SKIP3. Supply Java, Rscript, the executable JAR, the qvalue source archive and '
              'the original AIDA Figure 3 workbook. See the grouped guide.', file=sys.stderr)
        return 3
    try:
        observations = aida.extract(study)
    except ImportError:
        print('SKIP3. Install openpyxl where permitted or skip this check.', file=sys.stderr)
        return 3
    args.out.mkdir(parents=True, exist_ok=False)
    source = args.out/'source'
    extract_source(archive, source)
    tests = synthetic_and_expression(args, source)
    r = sp.check_output([args.rscript, '--vanilla', '-e', 'cat(R.version.string)'], text=True)
    cases = {label: run(args,source,label,tests) for label in CASES}
    result = run(args,source,'AIDA',observations)
    require((result['rows'],result['families'],result['failed']) == (22768,86,20), 'Check AIDA counts')
    require(all(x['failed'] < x['families'] for x in cases.values()), 'No successful comparison')
    report = dict(r=r, source_url=URL, source_sha256=DIGEST, workbook_url=aida.URL,
                  workbook_sha256=aida.DIGEST, cases=cases, AIDA=result,
                  scope='Independent qvalue 2.30.0 source functions. AIDA Figure 3 replication '
                        'statistics in two overlapping selections. No raw cohort fits.')
    (args.out/'comparison.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf8')
    print('PASS. Eight source cases and 86 AIDA families including 20 failed fits.')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, sp.SubprocessError) as error:
        print('FAIL2. Review the input digests, runtime and comparison diagnostics.',error,file=sys.stderr)
        sys.exit(2)
