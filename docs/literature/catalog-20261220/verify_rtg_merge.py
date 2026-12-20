#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check packaged rtg-merge against upstream VCF fixtures and a phased HG002 control.

Use Python 3.11+, unmodified 3.12.1 RTG.jar and the rtg_merge_examples.py output.
Supply --fixtures DIR for fully offline use. Otherwise only the six pinned
upstream text VCFs are read over HTTPS. All RTG inputs are private copies.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

ROOT = ('https://raw.githubusercontent.com/RealTimeGenomics/rtg-tools/'
        '32d4c2d2d340cb0288f68ddd008d29564bcfef13/test/com/rtg/vcf/resources/')
RUNTIME = 'fe560a3f2c939f2011e2b10d9dbece657aa45974cc78d3dcc25fd37233aa37b4'
FIXTURES = {
    'vcfmerge-na12889.vcf': '1d376c4cb0d657876f13bed0a480a7781d42387fd0fd2018d1da0e8494872c26',
    'vcfmerge-na12880.vcf': '16859b6963f1470caa8aa4576c0abb241dc9b0655046064d84c956a3fba1a1ce',
    'vcfmerge_out_drop.vcf': '4077fafa9e0a8764e9a1d1033eeeefd71d8993b8ee6bf310c1159065abbd3208',
    'vcfmerge_out_preserve.vcf': '8f4936381a4644f50c633229dcbbd5038b8d749d077115f2f002097f4ff41697',
    'vcfmerge_out_no-merge-alts.vcf': '8f4936381a4644f50c633229dcbbd5038b8d749d077115f2f002097f4ff41697',
    'vcfmerge_out_no-merge.vcf': 'f8bbbc7271cabbd65fea3324a210827f3c5f2f660827193a5e37e8686d9b0ba3',
}
EXAMPLES = {
    'sv.vcf': '7aa067513c405d4fe65c80f4340725994e3a86f0545db226d980085a82533c1b',
    'small.vcf': 'ae732d337e735577dd784459b848fa7e656effeaed6c29d364493b12ec377546',
}
MODES = {
    'default': ([], 'drop'),
    'preserve': (['--preserve-formats'], 'preserve'),
    'same-alt': (['--no-merge-alts'], 'no-merge-alts'),
    'separate': (['--no-merge-records'], 'no-merge'),
}


class Unavailable(Exception):
    pass


def sha(path):
    with path.open('rb') as data:
        return hashlib.file_digest(data, 'sha256').hexdigest()


def read_vcf(path):
    with (gzip.open if path.name.endswith('.gz') else open)(path, 'rt', encoding='utf8') as source:
        # Exclude generated command lines, run IDs and provenance from row comparisons.
        return [line.rstrip('\r\n') for line in source if not line.startswith('##')]


def digest(data):
    return hashlib.sha256(('\n'.join(data) + '\n').encode()).hexdigest()


def positions(lines):
    records = defaultdict(list)
    for line in lines[1:]:
        row = line.split('\t')
        records[row[0], int(row[1])].append(row)
    return records


def metrics(lines):
    by_position = positions(lines)
    sizes = Counter()
    for line in lines[1:]:
        row = line.split('\t')
        alts = row[4].split(',')
        sizes['multi'] += int(len(alts) > 1)
        sizes['symbol'] += any(a == '*' or '<' in a or '[' in a or ']' in a for a in alts)
        for entry in row[9:]:
            gt = dict(zip(row[8].split(':'), entry.split(':'))).get('GT', '.')
            kind = ('missing' if '.' in gt else 'unphased' if '/' in gt else 'phased' if '|' in gt else 'haploid')
            sizes[kind] += 1
    return [len(lines[0].split('\t')) - 9, len(lines) - 1, sizes['phased'], sizes['unphased'],
            sizes['missing'], sizes['haploid'], sizes['symbol'], sizes['multi'], len(lines) - 1 - len(by_position)]


def inspect(out, a, b, result):
    data = [read_vcf(a), read_vcf(b), result]
    with (out / 'summary.tsv').open(encoding='utf8') as source:
        rows = list(csv.reader(source, delimiter='\t'))[1:]
    assert [r[0] for r in rows] == ['first', 'second', 'merged']
    assert [list(map(int, r[1:])) for r in rows] == list(map(metrics, data))
    x, y, z = map(positions, data)
    assert set(z) == set(x) | set(y)
    collisions = {}
    for key in z:
        na, nb, nm = len(x.get(key, [])), len(y.get(key, [])), len(z[key])
        assert 1 <= nm <= na + nb
        if na + nb > 1:
            collisions[key] = [na, nb, nm, na + nb - nm]
    with (out / 'collisions.tsv').open(encoding='utf8') as source:
        audit = list(csv.reader(source, delimiter='\t'))[1:]
    assert len(audit) == len(collisions)
    assert {(r[0], int(r[1])): list(map(int, r[2:])) for r in audit} == collisions
    collapsed = sum(r[-1] for r in collisions.values())
    if collapsed:
        assert 'MERGED RECORDS' in (out / 'WARNINGS.md').read_text(encoding='utf8')
    assert (out / 'merged.vcf.gz.tbi').stat().st_size > 0
    return dict(records=len(result)-1, shared=len(set(x) & set(y)), distinct=len(z), collapsed=collapsed,
                data_sha256=digest(result[1:]), phased_gt=metrics(result)[2],
                summary_sha256=sha(out / 'summary.tsv'), collisions_sha256=sha(out / 'collisions.tsv'))


def execute(cmd, cwd, expected=0):
    env = {k: v for k, v in os.environ.items()
           if k.upper() not in {'JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', '_JAVA_OPTIONS', 'CLASSPATH'}}
    p = subprocess.run(list(map(str, cmd)), cwd=cwd, env=env, capture_output=True, timeout=240)
    if p.returncode != expected:
        raise ValueError(f'Exit {p.returncode}, expected {expected}. ' +
                         p.stderr.decode(errors='replace')[-520:])
    return p.stderr


def check(args, folder):
    for name, expected in FIXTURES.items():
        if args.fixtures:
            payload = (args.fixtures / name).read_bytes()
        else:
            try:
                with urlopen(ROOT + name, timeout=40) as response:
                    payload = response.read(1024 * 1024)
            except (OSError, HTTPException) as problem:
                raise Unavailable('Supply the upstream control VCFs with --fixtures DIR.') from problem
        if hashlib.sha256(payload).hexdigest() != expected:
            raise ValueError('Check the original RTG fixture ' + name)
        (folder / name).write_bytes(payload)
    sv, small = (args.examples / k for k in EXAMPLES)
    f1, f2 = (folder / k for k in list(FIXTURES)[:2])
    for key, expected in EXAMPLES.items():
        if sha(args.examples / key) != expected:
            raise ValueError('Regenerate the HG002 examples with rtg_merge_examples.py.')
    # Existing calls are compared under both input orders. No record is filtered.
    basic = [args.java, '-Dusage=false', '-Dtalkback=false', '-Djava.io.tmpdir=' + str(folder)]
    toolbox = [*basic, '-jar', args.jar, 'rtg-merge', '--no-config', '--no-log']
    original = [*basic, '-jar', args.rtg_jar]
    for p in (sv, small):
        (folder / p.name).write_bytes(p.read_bytes())
        execute([*original, 'bgzip', p.name], folder)
        execute([*original, 'index', p.name + '.gz'], folder)

    def run(key, first, second, opts=(), expected=0, state='completed', runtime=True):
        out = folder / key
        cmd = [*toolbox, '--first', first, '--second', second, '--out', out, *opts]
        if runtime:
            cmd.extend(['--rtg-jar', args.rtg_jar])
        stderr = execute(cmd, folder, expected)
        assert json.loads((out / 'analysis-status.json').read_bytes()) == dict(status=state, exit_code=expected)
        warnings = (out / 'WARNINGS.md').read_text(encoding='utf8')
        manifest = (out / 'manifest.yaml').read_text(encoding='utf8')
        if expected:
            label = 'SKIP3' if expected == 3 else 'FAIL2'
            assert label in warnings and label.encode() in stderr
            assert not list(out.glob('*.tsv')) and not list(out.glob('*.vcf*'))
            assert not any(p.is_dir() for p in out.iterdir())
        else:
            assert 'CHECK INPUT ORDER' in warnings and b'CHECK INPUT ORDER' in stderr
            assert all(h in manifest for h in (RUNTIME, sha(first), sha(second)))
            if '--force-merge' in opts:
                assert 'HEADER OVERRIDE' in warnings
        return out

    cases, seen = {}, {}
    for mode, (_, suffix) in MODES.items():
        name = 'fixture-' + mode
        out = run(name, f1, f2, ['--mode', mode, '--samples', 'distinct'])
        data = read_vcf(out / 'merged.vcf.gz')
        assert data == read_vcf(folder / ('vcfmerge_out_' + suffix + '.vcf')), name
        cases[name] = inspect(out, f1, f2, data)
        print(name, cases[name]['records'], flush=True)

    for mode in (*MODES, 'reverse'):
        reverse = mode == 'reverse'
        first, second = (small, sv) if reverse else (sv, small)
        selected = 'default' if reverse else mode
        opts = ['--mode', selected, '--force-merge', 'DP,AD,END']
        # Also exercise direct BGZF input, without depending on the caller's indexes.
        x = folder / (first.name + '.gz') if reverse else first
        y = folder / (second.name + '.gz') if reverse else second
        out = run('hg002-' + mode, x, y, opts)
        direct = 'original-' + mode + '.vcf.gz'
        execute([*original, 'vcfmerge', *MODES[selected][0], '-f', 'DP,AD,END', '-o', direct,
                 first.name + '.gz', second.name + '.gz'], folder)
        merged = out / 'merged.vcf.gz'
        data = read_vcf(merged)
        assert data == read_vcf(folder / direct), mode
        # Check header declarations independently of generated command and run metadata.
        def definitions(path):
            with gzip.open(path, 'rt', encoding='utf8') as f:
                return [s for s in f if s.startswith(('##FORMAT=', '##FILTER=', '##INFO=', '##contig=', '##ALT='))]
        assert definitions(merged) == definitions(folder / direct)
        k = 'hg002-' + mode
        cases[k] = inspect(out, x, y, data)
        assert cases[k]['shared'] == 30 and cases[k]['distinct'] == 5926
        if selected == 'default':
            seen[mode] = positions(data)
        if mode == 'default':
            current = sha(merged)
            execute([*toolbox, '--out', out], folder, 2)
            assert sha(merged) == current
        print(k, cases[k]['records'], flush=True)

    # Compare ordered GT strings only at collapsed starts. Different ALT lists can
    # imply different allele numbering even when the GT strings look identical.
    a, b = seen['default'], seen['reverse']
    changed = sum(len(a[k]) == len(b[k]) == 1 and a[k][0][9].split(':')[0] != b[k][0][9].split(':')[0]
                  for k in a)
    assert changed == 14
    def alleles(row):
        # Compare the actual bases and the phase convention. Retain partial missing calls.
        choices = [row[3]] + row[4].split(',')
        gt = row[9].split(':')[0]
        ordered = '|' in gt
        value = [choices[int(i)] if i != '.' else '.' for i in gt.replace('|', '/').split('/')]
        return row[3], ordered, value if ordered else sorted(value)

    left, right = positions(read_vcf(sv)), positions(read_vcf(small))
    collapsed = [k for k in left.keys() & right.keys() if len(a[k]) == len(b[k]) == 1]
    assert len(collapsed) == 21
    assert all(alleles(a[k][0]) == alleles(left[k][0]) and
               alleles(b[k][0]) == alleles(right[k][0]) for k in collapsed)
    affected = [k for k in collapsed if alleles(a[k][0]) != alleles(b[k][0])]
    missing = sum('.' in alleles(b[k][0])[2] and '.' not in alleles(a[k][0])[2] for k in affected)
    assert (len(affected), missing) == (14, 3)
    run('conflict', sv, small, expected=2, state='failed')
    run('sample-mismatch', f1, f2, expected=2, state='failed')
    run('missing', sv, small, expected=3, state='skipped', runtime=False)
    empty = []
    for i in (1, 2):
        path = folder / f'header{i}.vcf'
        path.write_bytes(b''.join(s for s in small.read_bytes().splitlines(True) if s.startswith(b'#')))
        empty.append(path)
    out = run('empty', *empty, state='no_result')
    assert len(read_vcf(out / 'merged.vcf.gz')) == 1
    assert 'NO_RESULT' in (out / 'WARNINGS.md').read_text(encoding='utf8')
    for name, h in EXAMPLES.items():
        assert sha(args.examples / name) == h
    return dict(comparisons=cases, different_gt_strings=changed,
                different_resolved_genotypes=len(affected), newly_missing_on_reversal=missing,
                controls=['existing', 'conflict', 'sample-mismatch', 'missing', 'empty'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', default='java')
    for arg in ['jar', 'rtg-jar', 'examples', 'out']:
        parser.add_argument('--' + arg, required=True, type=Path)
    parser.add_argument('--fixtures', type=Path)
    args = parser.parse_args()
    if not __debug__ or sys.version_info < (3, 11):
        parser.error('Use Python 3.11+ with assertions enabled.')
    if args.out.exists():
        parser.error('Use a new report path.')
    args.jar, args.rtg_jar = args.jar.resolve(), args.rtg_jar.resolve()
    args.examples = args.examples.resolve()
    if os.path.dirname(args.java):
        args.java = str(Path(args.java).resolve())
    try:
        if sha(args.rtg_jar) != RUNTIME:
            raise ValueError('Use RTG Tools 3.12.1 from install_rtg.py.')
        pins = dict(jar=sha(args.jar), rtg=RUNTIME, examples=EXAMPLES, fixtures=FIXTURES,
                    verifier=sha(Path(__file__)))
        with TemporaryDirectory(prefix='rtg-merge-check-') as scratch:
            results = check(args, Path(scratch).resolve())
        assert sha(args.jar) == pins['jar'] and sha(args.rtg_jar) == RUNTIME
        with args.out.open('x', encoding='utf8') as f:
            json.dump(dict(status='verified', inputs=pins, cases=results), f, indent=2, allow_nan=False)
            f.write('\n')
        print('Verified RTG fixtures and HG002 comparison. P247 cohort calls remain unverified.')
    except (Unavailable, FileNotFoundError, PermissionError) as exc:
        print('SKIP3. Supply readable files, Java and a writable directory where permitted.', exc, file=sys.stderr)
        return 3
    except Exception as exc:
        import traceback
        print('FAIL2. Check the inputs and RTG messages.', traceback.extract_tb(exc.__traceback__)[-1],
              exc, file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
