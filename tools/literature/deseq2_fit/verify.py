# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare every row from deseq2-tools fit with DESeq2 1.52.0."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

CASES = ('wald', 'less', 'nested', 'joint', 'offset', 'estimated', 'mean', 'local', 'r045', 'neuron', 'retry')


def rows(path):
    with path.open(encoding='utf-8', newline='') as stream:
        yield from csv.reader(stream, delimiter='\t')


def options(data, rscript, complete=False):
    header, values = rows(data / 'settings.tsv')
    s = dict(zip(header, values, strict=True))
    args = ['--coefficient', s['coefficient'], '--minmu', s['minmu'],
            '--alpha', s['alpha'], '--filtering', s['filtering'].lower(),
            '--cooks', s['cooks'].lower()]
    for key in ('counts', 'design', 'size-factors', 'normalization-factors'):
        file = data / (key + '.tsv')
        if file.is_file():
            args.extend(['--' + key, file])
    if (data / 'reduced.tsv').exists():
        args.extend(['--test', 'lrt', '--reduced', data / 'reduced.tsv'])
    else:
        args.extend(['--alternative', s['alternative']])
    if data.name in ('mean', 'local') or complete:
        i = args.index('--size-factors')
        args[i:i+2] = ['--size-method', 'poscounts' if data.name == 'mean' else 'ratio']
    if data.name in ('estimated', 'mean', 'local') or complete:
        trend = data.name if data.name in ('local', 'mean') else 'parametric'
        args.extend(['--estimate-dispersions', trend, '--rscript', rscript])
    else:
        args.extend(['--dispersions', data / 'dispersions.tsv'])
        if data.name in ('neuron', 'retry'):
            args.extend(['--rscript', rscript])
    return args, float(s['alpha'])


def execute(command, args, dest, code=0):
    run = subprocess.run([*command, *args, '--out', dest], stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, errors='replace')
    if run.returncode != code:
        raise ValueError(f'{dest.name} exit {run.returncode}. {run.stdout[-1500:]}')
    if code:
        label = 'FAIL2' if code == 2 else 'SKIP3'
        warning = (dest / 'WARNINGS.md').read_text(encoding='utf-8')
        if label not in warning or label not in run.stdout or list(dest.glob('*.tsv')):
            raise ValueError(f'Incorrect failure handling for {dest.name}')


def check(data, dest, alpha):
    report = {}
    selected = []
    excluded = 0
    n = {'neuron': 36923, 'retry': 10}.get(data.name, 360)
    for table in ('expected', 'mu', 'hat', 'cooks', 'diagnostics', 'dispersions'):
        target = 'results' if table == 'expected' else table
        reference = rows(data / (table + '.tsv'))
        result = rows(dest / (target + '.tsv'))
        header = next(reference)
        if header != next(result):
            raise ValueError(f'Header mismatch in {table}')
        metrics = {}
        count = 0
        for left, right in zip(reference, result, strict=True):
            if left[0] != right[0] or len(left) != len(header):
                raise ValueError(f'Row mismatch in {table}')
            count += 1
            if table == 'expected':
                if left[-1] != 'NA' and float(left[-1]) < alpha:
                    selected.append(left[0])
                excluded += int(left[-2] == 'NA')
            for column, a, b in zip(header[1:], left[1:], right[1:], strict=True):
                key = table if table in ('mu', 'hat', 'cooks') else column
                rec = metrics.setdefault(key, dict(numeric=0, missing=0, max_abs=0., max_scaled=0.))
                if a == b == 'NA':
                    rec['missing'] += 1
                    continue
                if 'NA' in (a, b):
                    raise ValueError(f'Missing value mismatch in {table}, row {count}, {column}')
                actual, expected = float(b), float(a)
                if not (math.isfinite(actual) and math.isfinite(expected)):
                    raise ValueError(f'Nonfinite value in {table}, row {count}, {column}')
                diff = abs(actual-expected)
                scaled = diff / max(1, abs(expected))
                rec['numeric'] += 1
                rec['max_abs'] = max(rec['max_abs'], diff)
                rec['max_scaled'] = max(rec['max_scaled'], scaled)
                if (column == 'iterations' and diff) or scaled > 1e-8:
                    raise ValueError(f'{table}, row {count}, {column} expected {a}, received {b}')
        if count != n:
            raise ValueError(f'Wrong number of rows in {table}')
        report[target] = metrics
    hits = rows(dest / 'selected.tsv')
    if next(hits)[0] != 'gene' or [r[0] for r in hits] != selected:
        raise ValueError('Selected identifiers or order differ')
    audit = rows(dest / 'audit.tsv')
    fields = next(audit)
    retry = sum(row[fields.index('full_retry')] == 'true' for row in audit)
    if retry != {'neuron': 35, 'retry': 1}.get(data.name, 0):
        raise ValueError(f'Unexpected optimizer count {retry}')
    sizes = data / 'size-factors.tsv'
    if sizes.is_file():
        error = 0
        given = rows(sizes)
        fitted = rows(dest / sizes.name)
        if next(given) != next(fitted):
            raise ValueError('Invalid normalization headers')
        for (x, a), (y, b) in zip(given, fitted, strict=True):
            if x != y or not math.isclose(float(a), float(b), rel_tol=1e-12):
                raise ValueError('Incorrect size factors')
            error = max(error, abs(float(a) - float(b)))
        report['size_factor_max_abs'] = error
    return dict(rows=n, missing_p=excluded, selected=len(selected), alpha=alpha,
                full_retries=retry, comparisons=report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('jar', 'java', 'rscript', 'archive', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--controls', type=Path, help='Reuse a local reference.R run for the same input')
    a = parser.parse_args()
    with a.archive.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != '8ce6a4ea8e1ffe29c1bb2fe3a8a360be346bec2f84961de564c1181a328c17db':
            raise ValueError('Supply the original P228 bulkRNA-seq.zip from Zenodo 15391244')
    a.out.mkdir()
    controls = a.controls
    if controls is None:
        controls = a.out / 'controls'
        subprocess.run([a.rscript, '--vanilla', Path(__file__).with_name('reference.R'),
                        controls, a.archive], check=True)
    command = [a.java, '-Xmx3g', '-jar', a.jar, 'deseq2-tools', 'fit', '--no-config', '--no-log']
    cases = {}
    for key in (*CASES, 'neuron_complete'):
        complete = key == 'neuron_complete'
        data = controls / ('neuron' if complete else key)
        args, alpha = options(data, a.rscript, complete)
        dest = a.out / key
        execute(command, args, dest)
        cases[key] = check(data, dest, alpha)
        print(key, cases[key]['rows'], cases[key]['selected'], flush=True)
    negative = {}
    for key, case, code, flags in (
            ('need_optimizer', 'retry', 3, []),
            ('need_dispersion_package', 'estimated', 3, []),
            ('unavailable_r', 'retry', 3, ['--rscript', a.out / 'absent']),
            ('invalid_lrt', 'nested', 2, ['--alternative', 'less']),
            ('ambiguous_normalization', 'wald', 2, ['--size-method', 'ratio']),
            ('ambiguous_dispersion', 'wald', 2, ['--estimate-dispersions', 'mean']),
            ('unavailable_term', 'wald', 2, []),
            ('invalid_floor', 'wald', 2, [])):
        args, _ = options(controls / case, a.rscript)
        if '--rscript' in args:
            i = args.index('--rscript')
            del args[i:i+2]
        if key == 'unavailable_term':
            args[args.index('--coefficient')+1] = 'absent'
        if key == 'invalid_floor':
            args[args.index('--minmu')+1] = '0'
        execute(command, args + flags, a.out / key, code)
        negative[key] = code
    with (a.out / 'comparison.json').open('x', encoding='utf-8') as f:
        json.dump(dict(cases=cases, negative=negative), f, indent=2, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
