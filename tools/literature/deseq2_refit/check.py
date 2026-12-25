# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged deseq2-tools fit with the external DESeq2 1.52.0 reference.R controls."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess

TOLERANCE = 1e-8
RESULT = 'gene baseMean log2FoldChange lfcSE stat pvalue padj'.split()
DIAGNOSTICS = 'gene maxCooks deviance iterations'.split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, header=None):
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        columns = next(reader, [])
        require(columns and len(set(columns)) == len(columns) and (header is None or columns == header),
                f'{path.name}: unexpected header {columns}')
        if path.name == 'refit.tsv':
            require('gene' in columns, 'Missing gene column in refit.tsv')
        for i, row in enumerate(reader, 2):
            require(len(row) == len(columns), f'{path.name}: wrong field count on line {i}')
            yield dict(zip(columns, row, strict=True))


def options(data, rscript):
    settings, = rows(data / 'settings.tsv')
    args = ['--counts', data / 'counts.tsv', '--design', data / 'design.tsv',
            '--estimate-dispersions', settings['trend'], '--rscript', rscript,
            '--min-replicates-for-replace', settings['minimum'], '--minmu', settings['minmu'],
            '--alpha', settings['alpha'], '--filtering', settings['filtering'].lower(),
            '--cooks', settings['cooks'].lower()]
    for key in ('size-factors', 'normalization-factors'):
        file = data / (key + '.tsv')
        if file.is_file():
            args.extend(['--' + key, file])
    if settings['coefficient'] == 'NA':
        args.extend(['--contrast', data / 'contrast.tsv'])
    else:
        args.extend(['--coefficient', settings['coefficient']])
    if (data / 'reduced.tsv').is_file():
        args.extend(['--test', 'lrt', '--reduced', data / 'reduced.tsv'])
    return args, settings


def compare(metrics, field, expected, actual, where, exact=False):
    rec = metrics.setdefault(field, dict(numeric=0, missing=0, max_abs=0., max_scaled=0.))
    if expected == actual == 'NA':
        rec['missing'] += 1
        return
    require('NA' not in (expected, actual),
            f'{where} {field}: expected {expected}, received {actual}')
    a, b = float(expected), float(actual)
    require(math.isfinite(a) and math.isfinite(b), f'{where} {field}: nonfinite value')
    error = abs(a - b)
    scaled = error / max(1., abs(a))
    limit = 0. if exact else TOLERANCE
    require(scaled <= limit, f'{where} {field}: expected {expected}, received {actual} (scaled error {scaled})')
    rec['numeric'] += 1
    rec['max_abs'] = max(rec['max_abs'], error)
    rec['max_scaled'] = max(rec['max_scaled'], scaled)


def check(data, dest, settings):
    design = list(rows(data / 'design.tsv'))
    samples = [row['sample'] for row in design]
    cell = [tuple(float(v) for k, v in row.items() if k != 'sample') for row in design]
    eligible = {s for s, key in zip(samples, cell, strict=True) if cell.count(key) >= int(settings['minimum'])}
    observed_groups = list(rows(dest / 'replaceable.tsv', ['sample', 'replaceable']))
    require(observed_groups == [dict(sample=s, replaceable=str(s in eligible).lower()) for s in samples],
            'Replicate thresholds or sample order differ')
    require(not list(dest.glob('private-*')) and not list(dest.rglob('*.rds')), 'Private trend data retained')
    require((dest / 'WARNINGS.md').is_file(), 'Missing replacement warning')
    ledger = {}
    for item in rows(dest / 'replacements.tsv', 'gene sample original replacement cooks'.split()):
        key = item['gene'], item['sample']
        require(key not in ledger and item['sample'] in eligible, f'Ineligible or duplicate assignment {key}')
        ledger[key] = item
    require(samples and len(samples) == len(set(samples)), 'Empty design or duplicate sample')
    matrix = ['gene', *samples]
    genes = []
    metrics = {}
    selected = []
    reference = rows(data / 'expected.tsv', RESULT)
    results = rows(dest / 'results.tsv', RESULT)
    for left, right in zip(reference, results, strict=True):
        gene = left['gene']
        require(gene and gene == right['gene'], f'Result gene order differs at {gene}')
        genes.append(gene)
        for field in RESULT[1:]:
            compare(metrics, field, left[field], right[field], gene)
        if left['padj'] != 'NA' and float(left['padj']) < float(settings['alpha']):
            selected.append(right)
    require(genes and len(set(genes)) == len(genes), 'Empty result family or duplicate gene')
    require(list(rows(dest / 'selected.tsv', RESULT)) == selected, 'Selected rows or order differ')

    flagged = set()
    diagnostics = rows(data / 'diagnostics.tsv', 'gene dispersion maxCooks replace deviance iterations'.split())
    actual = rows(dest / 'diagnostics.tsv', DIAGNOSTICS)
    dispersions = rows(dest / 'dispersions.tsv', ['gene', 'dispersion'])
    for gene, left, right, disp in zip(genes, diagnostics, actual, dispersions, strict=True):
        require(gene == left['gene'] == right['gene'] == disp['gene'], f'Diagnostic gene order differs at {gene}')
        compare(metrics, 'dispersion', left['dispersion'], disp['dispersion'], gene)
        for field in DIAGNOSTICS[1:]:
            compare(metrics, field, left[field], right[field], gene, exact=field == 'iterations')
        flag = left['replace']
        require(flag in ('TRUE', 'FALSE', 'NA', '1', '0'), f'Unexpected replace flag for {gene}: {flag}')
        if flag in ('TRUE', '1'):
            flagged.add(gene)
    # DESeq2 may flag a gene without changing any count in an eligible design cell.
    flags = list(rows(dest / 'refit.tsv', 'gene assignments changed status'.split()))
    refit = {row['gene']: row for row in flags}
    require(len(refit) == len(flags), 'Duplicate gene in refit.tsv')
    require(set(refit) == flagged, f'Refit membership differs: {sorted(set(refit) ^ flagged)[:10]}')

    changed_cells = changed_genes = newly_zero = 0
    counts = rows(data / 'counts.tsv', matrix)
    replaced = rows(data / 'replacement-counts.tsv', matrix)
    observed = rows(dest / 'replacement-counts.tsv', matrix)
    original_cooks = rows(data / 'cooks.tsv', matrix)
    cooks = rows(dest / 'cooks.tsv', matrix)
    audit = rows(dest / 'audit.tsv')
    for gene, raw, left, right, before, after, status in zip(
            genes, counts, replaced, observed, original_cooks, cooks, audit, strict=True):
        require(status['gene'] == gene, 'Audit order differs')
        require(gene == raw['gene'] == left['gene'] == right['gene'] == before['gene'] == after['gene'],
                f'Matrix gene order differs at {gene}')
        changes = assignments = 0
        for sample in samples:
            where = f'{gene} {sample}'
            compare(metrics, 'cooks', before[sample], after[sample], where)
            compare(metrics, 'replacement_counts', left[sample], right[sample], where, exact=True)
            item = ledger.pop((gene, sample), None)
            if item is not None:
                require(gene in flagged and item['original'] == raw[sample] and item['replacement'] == left[sample]
                        and item['cooks'] == after[sample], f'Incorrect assignment at {where}')
                assignments += 1
            if int(raw[sample]) != int(left[sample]):
                require(item is not None, f'Unreported replacement at {where}')
                changes += 1
        zero = gene in flagged and all(int(left[s]) == 0 for s in samples)
        require((status['status'] == 'replaced-zero') == zero, f'Newly zero audit differs at {gene}')
        if gene in flagged:
            require(refit[gene] == dict(gene=gene, assignments=str(assignments), changed=str(changes),
                                        status='replaced-zero' if zero else 'refit'), f'Incorrect refit entry for {gene}')
        if changes:
            require(gene in flagged, f'Replacement on an unflagged gene: {gene}')
            changed_cells += changes
            changed_genes += 1
            newly_zero += all(int(left[s]) == 0 for s in samples)
    require(not ledger, 'Extra assignments in replacements.tsv')
    totals = dict(genes=len(genes), cells=len(genes) * len(samples), selected=len(selected),
                  missing_p=metrics['pvalue']['missing'], flagged=len(flagged), changed_genes=changed_genes,
                  unchanged_flagged=len(flagged) - changed_genes, changed_cells=changed_cells,
                  newly_zero=newly_zero, numeric=sum(m['numeric'] for m in metrics.values()),
                  missing=sum(m['missing'] for m in metrics.values()))
    return dict(samples=len(samples), settings=settings, counts=totals, comparisons=metrics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('jar', 'rscript', 'controls', 'out', 'report'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--case', '--cases', action='extend', nargs='+', metavar='NAME',
                        help='Run named control directories only (default: all subdirectories)')
    args = parser.parse_args()
    if not os.environ.get('JAVA_HOME'):
        parser.error('Set JAVA_HOME to the Java installation containing bin/java')
    java = Path(os.environ['JAVA_HOME']) / 'bin' / ('java.exe' if os.name == 'nt' else 'java')
    for file in (java, args.jar, args.rscript):
        require(file.is_file(), f'Missing runtime or package. Supply an existing file: {file}')
    available = {p.name: p for p in args.controls.iterdir() if p.is_dir()}
    names = sorted(set(args.case or available))
    require(names, 'No reference controls found. Run reference.R first.')
    require(set(names) <= available.keys(), f'Unknown controls: {sorted(set(names) - available.keys())}')
    require(not args.report.exists(), 'Choose an unused --report file')
    args.out.mkdir()
    command = [java, '-Xmx3g', '-jar', args.jar.resolve(), 'deseq2-tools', 'fit', '--no-config', '--no-log']
    cases = {}
    totals = {}
    for name in names:
        data = available[name].resolve()
        dest = (args.out / name).resolve()
        options_for_case, settings = options(data, args.rscript.resolve())
        run = subprocess.run([*command, *options_for_case, '--out', dest], stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, encoding='utf-8', errors='replace', timeout=2400)
        if run.returncode:
            warning = dest / 'WARNINGS.md'
            detail = warning.read_text(encoding='utf-8')[:1200] if warning.is_file() else ''
            raise SystemExit(f'{name} exited {run.returncode}. Review the runtime and inputs, then rerun '
                             f'in a new directory.\n{run.stdout[-1500:]}\n{detail}')
        try:
            case = check(data, dest, settings)
        except (ValueError, KeyError, OSError) as exc:
            raise ValueError(f'{name}: {exc}') from exc
        cases[name] = case
        for key, value in case['counts'].items():
            totals[key] = totals.get(key, 0) + value
        print(name, case['counts'], flush=True)
    report = dict(case_count=len(cases), totals=totals, cases=cases, scaled_tolerance=TOLERANCE)
    with args.report.open('x', encoding='utf-8', newline='\n') as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
