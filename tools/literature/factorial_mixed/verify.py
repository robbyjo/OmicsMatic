# SPDX-License-Identifier: GPL-3.0-or-later
"""Numerical controls for factorial mixed. Requires Python 3.11+, openpyxl and pypdf."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
import subprocess
from pathlib import Path

import openpyxl
import pypdf

# source sheet, first row, visit count, column counts, 1-based supplementary pages
PANELS = {
    'fig1b': ('Fig1', 5, 8, (6, 6, 6, 6), (5, 6)),
    'fig4a1': ('Fig 4', 4, 8, (9, 8, 11), (9,)),
    'fig4a2': ('Fig 4', 15, 8, (7, 6, 9), (10,)),
    'fig4d': ('Fig 4', 37, 8, (8, 9, 8, 11, 6, 7), (11, 12, 13)),
    'fig4e': ('Fig 4', 49, 13, (4, 4, 4, 5), (14, 15, 16)),
}
# Verify actual PDF labels rather than assuming every page retained its order.
LABELS = {
    'fig1b': ('CTR', 'Fasting', 'TMX', 'Fasting + TMX'),
    'fig4a1': ('MCF7 WT Tamoxifen', 'MCF7 WT Fasting', 'TMX+Fasting'),
    'fig4a2': ('MCF7 GR KO Tamoxifen 45mg/kg', 'MCF7 GR KO fasted', 'MCF7 GR KO TMX+Fasting'),
    'fig4d': ('MCF7 WT CTR', 'MCF7 WT TMX', 'MCF7 WT fasted', 'TMX+Fasting',
              'MCF7 DEXA', 'MCF7 DEXA+TMX'),
    'fig4e': ('Vehicle', 'Tamoxifen', 'Dexamethasone', 'Tamoxifen + Dexamethasone'),
}
EXAMPLES = ('balanced', 'incomplete', 'experiment', 'single')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def prepare(root, workbook, supplement):
    require(digest(workbook) == 'f75f7a9c3d035dba85770c8f9c4c36d37ca82c5e1060df2a09eab6ab89805261',
            'Use the original P020 source workbook')
    require(digest(supplement) == '063f7403c439950668991b347e9f6ff1d84f20c93c5eaf18db9fdf2e765ca8eb',
            'Use the original P020 supplementary PDF')
    book = openpyxl.load_workbook(workbook, data_only=True)
    pdf = pypdf.PdfReader(supplement)
    for key, (sheet, start, count, widths, pages) in PANELS.items():
        dest = root / key
        dest.mkdir()
        ws = book[sheet]
        visits = [ws.cell(r, 1).value for r in range(start, start + count)]
        with (dest / 'input.tsv').open('x', newline='', encoding='utf-8') as stream:
            w = csv.writer(stream, delimiter='\t', lineterminator='\n')
            w.writerow(['subject', 'A', 'B', 'value'])
            col = 2
            for i, width in enumerate(widths, 1):
                for j in range(col, col + width):
                    for r, day in enumerate(visits, start):
                        x = ws.cell(r, j).value
                        w.writerow([openpyxl.utils.get_column_letter(j), f'G{i}', day,
                                    'NA' if x is None else x])
                col += width
        # Compare in source order, retaining both visit scales. Dates are never inferred.
        rows, days = [], []
        order = list(itertools.combinations(range(1, len(widths) + 1), 2))
        for page in pages:
            for line in pdf.pages[page-1].extract_text().splitlines():
                match = re.fullmatch(r'(?:Day\s*)?(\d+)', line.strip())
                if match:
                    days.append(int(match[1]))
                if 'vs.' not in line:
                    continue
                t = len(rows) // len(order)
                require(t + 1 == len(days), f'{key} shifted visit label')
                left, right = order[len(rows) % len(order)]
                pair = ' '.join(line.split()[:-6]).split(' vs. ')
                require(pair == [LABELS[key][left-1], LABELS[key][right-1]], 'Unexpected PDF labels')
                delta, low, sep, high, stars, prob = line.replace(',', '.').split()[-6:]
                require(sep == 'to' and stars in ('ns', '*', '**', '***', '****'), 'Unexpected PDF row')
                rows.append([visits[t], days[t], f'G{left}', f'G{right}', delta, low, high, prob])
        require(len(days) == count and len(rows) == count * len(order), key + ' wrong row count')
        with (dest / 'published.tsv').open('x', newline='', encoding='utf-8') as stream:
            w = csv.writer(stream, delimiter='\t', lineterminator='\n')
            w.writerow(['sheet_day', 'pdf_day', 'first', 'second', 'difference', 'lower', 'upper', 'adjusted'])
            w.writerows(rows)


def run(cmd, controls, out):
    for key in (*EXAMPLES, *PANELS):
        data = controls / key
        design = 'block' if key == 'experiment' else 'matched'
        mode = 'B' if key == 'single' else 'A-within-B'
        methods = ['Satterthwaite', 'Kenward-Roger', 'legacy']
        if key in PANELS:
            methods.append('observed-welch')
        for method in methods:
            dest = out / (key + '-' + method)
            flags = ['--input', data / 'input.tsv', '--out', dest, '--design', design,
                     '--compare', mode, '--adjust', 'tukey']
            if method == 'observed-welch':
                flags.extend(['--posthoc', method])
            else:
                flags.extend(['--df', method.lower()])
            result = subprocess.run([*cmd, *flags], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, errors='replace')
            require(result.returncode == 0, f'{key} {method} failed {result.stdout[-500:]}')
        print(key, flush=True)


def compare_columns(left, right, columns):
    error = {}
    for i, (a, b) in enumerate(zip(left, right, strict=True), 1):
        for k, j in columns.items():
            x, y = float(a[k]), float(b[j])
            require(math.isfinite(x) and math.isfinite(y), f'Invalid {k} at {i}')
            diff = abs(x-y)/max(1., abs(y))
            error[k] = max(error.get(k, 0.), diff)
    return error


def paper(data, dest):
    hits = dict(difference=0, lower=0, upper=0, adjusted=0, decision=0)
    discrepant = []
    largest = 0.
    visits = {}
    reference = read(data / 'published.tsv')
    rows = read(dest / 'pairs.tsv')
    for i, (left, right) in enumerate(zip(rows, reference, strict=True), 1):
        require((left['first'], left['second'], left['family']) ==
                (right['first'], right['second'], 'B=' + right['sheet_day']), f'Order mismatch at {i}')
        visits[right['sheet_day']] = right['pdf_day']
        mismatch = []
        for name in ('difference', 'lower', 'upper'):
            x, y = float(left[name]), float(right[name])
            scale = 10**(math.floor(math.log10(abs(y)))-3) if y else 0
            match = abs(x-y) <= .5*scale + 1e-8
            hits[name] += int(match)
            if not match:
                mismatch.append(name)
        p, printed = float(left['adjusted']), right['adjusted']
        q = float(printed.lstrip('<>'))
        match = p < q if printed.startswith('<') else p > q if printed.startswith('>') else abs(p-q) <= 5e-5
        if not match:
            mismatch.append('adjusted')
        if printed[0] not in '<>':
            largest = max(largest, abs(p-q))
        hits['adjusted'] += int(match)
        hits['decision'] += int((p < .05) == (q < .05))
        if mismatch:
            discrepant.append(dict(row=i, day=right['sheet_day'], first=left['first'],
                                   second=left['second'], fields=mismatch, calculated=p, published=printed))
    return dict(rows=len(rows), agrees=hits, sheet_day_to_pdf_day=visits,
                largest_uncensored_p_difference=largest, differences=discrepant)


def check(controls, out):
    cases = {}
    for key in (*EXAMPLES, *PANELS):
        data = controls / key
        ref = read(data / 'fit.tsv')
        inputs = read(data / 'input.tsv')
        blocks = {r['subject'] for r in inputs}
        groups = {r['A'] for r in inputs}
        observed = sum(r['value'] != 'NA' for r in inputs)
        p = len(read(data / 'cells.tsv'))
        report = dict(subjects=len(blocks), observed=observed, missing=len(inputs)-observed)
        for method in ('Satterthwaite', 'Kenward-Roger', 'legacy'):
            dest = out / (key + '-' + method)
            model, = read(dest / 'model.tsv')
            require(model['df_method'] == method.lower() and int(model['observed']) == observed
                    and int(model['missing']) == report['missing'], 'Mismatch in fitted rows')
            se = 'kr' if method == 'Kenward-Roger' else 'se'
            errors = dict(fit=compare_columns([model], ref, {'random_variance': 'random',
                          'residual_variance': 'residual', 'log_likelihood': 'logLik'}),
                          cells=compare_columns(read(dest / 'cells.tsv'), read(data / 'cells.tsv'),
                                                {'estimate': 'estimate', 'se': se}))
            omnibus = read(dest / 'anova.tsv')
            pairs = read(dest / 'pairs.tsv')
            if method == 'legacy':
                df = observed - p - len(blocks) + (1 if key == 'experiment' else len(groups))
                require(all(float(r['error_df']) == df for r in omnibus) and
                        all(float(r['df']) == df for r in pairs), 'Incorrect design df')
                errors['anova'] = compare_columns(omnibus, read(data / 'Satterthwaite.tsv'),
                                                   {'df': 'num', 'F': 'F'})
                errors['pairs'] = compare_columns(pairs, read(data / 'Satterthwaite-pairs.tsv'),
                                                   dict(difference='difference', se='se', t='t'))
            else:
                errors['anova'] = compare_columns(omnibus, read(data / (method + '.tsv')),
                                                   {'df': 'num', 'error_df': 'den', 'F': 'F', 'p': 'p'})
                errors['pairs'] = compare_columns(pairs, read(data / (method + '-pairs.tsv')),
                                                   {k: k for k in ('difference', 'se', 'df', 't', 'p',
                                                                     'adjusted', 'lower', 'upper')})
            report[method] = dict(effects=len(omnibus), pairs=len(pairs), max_scaled_error=errors)
            if key in PANELS:
                stats = paper(data, dest)
                report[method]['published_matches'] = stats['agrees']
        if key in PANELS:
            report['observed_welch'] = paper(data, out / (key + '-observed-welch'))
            report['welch_vs_R'] = compare_columns(
                read(out / (key + '-observed-welch') / 'pairs.tsv'), read(data / 'observed-welch.tsv'),
                {k: k for k in ('difference', 'se', 'df', 't', 'p', 'adjusted', 'lower', 'upper')})
        cases[key] = report
    return cases


def validate(cases):
    maximum = 0.
    for key, case in cases.items():
        for df in ('Satterthwaite', 'Kenward-Roger', 'legacy'):
            for errors in case[df]['max_scaled_error'].values():
                maximum = max(maximum, *errors.values())
        if key in PANELS:
            maximum = max(maximum, *case['welch_vs_R'].values())
            actual = case['observed_welch']
            expected = 66 if key == 'fig4e' else actual['rows']
            require(actual['agrees']['adjusted'] == expected, key + ' changed published comparison')
            require(actual['agrees']['decision'] == actual['rows'], key + ' unexpected 0.05 decision')
            if key == 'fig4e':
                mismatch = [(r['day'], r['first'], r['second']) for r in actual['differences']
                            if 'adjusted' in r['fields']]
                require(mismatch == [(d, a, b) for d in ('18', '21', '23', '25')
                                     for a, b in (('G1', 'G2'), ('G2', 'G3'), ('G2', 'G4'))],
                        'Verify source group ordering and discrepant rows')
    require(maximum < 1e-5, f'R comparison outside tolerance {maximum}')
    return maximum


def failures(cmd, controls, out):
    failures = {}
    f = controls / 'incomplete' / 'input.tsv'
    for key, code, source, opts in (
            ('absent', 3, out / 'absent.tsv', []),
            ('unknown_df', 2, f, ['--df', 'residual']),
            ('adjust_only', 2, f, ['--adjust', 'sidak']),
            ('joint_range', 2, f, ['--compare', 'A-within-B', '--family', 'joint']),
            ('dependent_welch', 2, f, ['--compare', 'B-within-A', '--posthoc', 'observed-welch']),
            ('crossed_welch', 2, controls / 'experiment' / 'input.tsv',
             ['--design', 'block', '--compare', 'A-within-B', '--posthoc', 'observed-welch']),
            ('wrong_matching', 2, controls / 'experiment' / 'input.tsv', []),
            ('invalid_level', 2, f, ['--alpha', '1'])):
        dest = out / key
        rec = subprocess.run([*cmd, '--input', source, '--out', dest, *opts], stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True, errors='replace')
        status = 'SKIP3' if code == 3 else 'FAIL2'
        require(rec.returncode == code and status in rec.stdout
                and status in (dest / 'WARNINGS.md').read_text(encoding='utf-8')
                and not list(dest.glob('*.tsv')), key + ' invalid failure handling')
        failures[key] = code
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('out', 'jar', 'java', 'workbook', 'supplement'):
        parser.add_argument('--' + name, required=True, type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--rscript', type=Path)
    source.add_argument('--controls', type=Path, help='Reuse an earlier reference.R comparison')
    args = parser.parse_args()
    args.out.mkdir()
    panel = args.out / 'inputs'
    panel.mkdir()
    prepare(panel, args.workbook, args.supplement)
    if args.rscript:
        controls = panel
        subprocess.run([args.rscript, '--vanilla', Path(__file__).with_name('reference.R'), controls],
                       check=True)
    else:
        controls = args.controls
        for f in panel.glob('*/*.tsv'):
            require(digest(controls / f.parent.name / f.name) == digest(f), 'Study inputs have changed')
    command = [args.java, '-Xmx2g', '-jar', args.jar, 'factorial', 'mixed', '--no-config', '--no-log']
    run(command, controls, args.out)
    cases = check(controls, args.out)
    maximum = validate(cases)
    negative = failures(command, controls, args.out)
    with (args.out / 'comparison.json').open('x', encoding='utf-8') as stream:
        json.dump(dict(cases=cases, max_scaled_error=maximum, negative=negative),
                  stream, indent=2, allow_nan=False)
        stream.write('\n')
    print('Largest scaled error against R', maximum)


if __name__ == '__main__':
    main()
