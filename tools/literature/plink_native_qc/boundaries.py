#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Java QC on synthetic BED calls using integer counts and rational conditional HWE."""
import argparse
import csv
from fractions import Fraction
import json
from math import comb, isclose
from pathlib import Path
import shutil
import subprocess
import tempfile


MAF = 'MAF_OR_MAC'
HWE = 'HWE_OR_EXPLICIT_UNREPORTABLE_POLICY'
PEOPLE = range(101)
CONTROLS = set(range(50)) | {100}


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def panel():
    # A1 copies. Only participant 100 has any missing calls, including on a
    # common marker which always survives. The other 100 yield 200 alleles.
    def rare(*carriers, missing=False):
        return [None if i == 100 and missing else int(i in carriers) for i in PEOPLE]

    return {
        'at_maf': rare(0, 1, missing=True),
        'at_maf_flipped': [None if v is None else 2 - v for v in rare(0, 1, missing=True)],
        'at_hwe': rare(0, 50, 51),
        'at_both': rare(0, 50, missing=True),
        'to_maf': rare(0, 1, 100),
        'to_hwe': rare(0, 50, 51, 100),
        'to_both': rare(0, 50, 100),
        'below_maf': rare(0, 1),
        'rare': rare(0, missing=True),
        'below_hwe': [2] * 3 + [0] * 98,
        'common': [0, 1, 1, 2] * 25 + [None],
    }


def packed(markers):
    codes = {2: 0, None: 1, 1: 2, 0: 3}
    data = bytearray(b'\x6c\x1b\x01')
    for row in markers:
        for j in range(0, len(row), 4):
            data.append(sum(codes[x] << (2 * k) for k, x in enumerate(row[j:j + 4])))
    return data


def write_panel(root, calls, people=PEOPLE):
    def lines(name, rows):
        (root / name).write_bytes(('\n'.join(rows) + '\n').encode('ascii'))

    lines('panel.fam', [f'F{i} S{i} 0 0 1 -9' for i in people])
    lines('panel.bim', [f'1 {v} 0 {j + 1} A C' for j, v in enumerate(calls)])
    lines('samples.tsv', ['fid\tiid\tinclude\tgroup'] + [
        f"F{i}\tS{i}\tyes\t{'control' if i in CONTROLS else 'case'}" for i in people])
    (root / 'panel.bed').write_bytes(packed(calls.values()))


def probability(counts, mode):
    """Count arrangements of a fixed number of A1 copies in paired allele slots."""
    aa, het, bb = counts
    n = aa + het + bb
    a1 = 2 * aa + het
    ways = {h: comb(n, h) * comb(n - h, (a1 - h) // 2) * 2**h
            for h in range(a1 % 2, min(a1, 2 * n - a1) + 1, 2)}
    total = comb(2 * n, a1)
    check(sum(ways.values()) == total, 'HWE enumeration lost mass')
    less = sum(w for w in ways.values() if w < ways[het])
    tied = sum(w for w in ways.values() if w == ways[het])
    return Fraction(2 * less + (1 if mode == 'midp' else 2) * tied, 2 * total)


def expected(calls, options):
    # Sequential screening stops at the first failure. Final checks report
    # every violated criterion without applying a second round of exclusions.
    def passes(value, cutoff, key):
        return value > cutoff if options.get(key, 'ge') == 'gt' else value >= cutoff

    hwe = {}
    frequency = {}
    retained = [i for i in PEOPLE if all(row[i] is not None for row in calls.values())]
    check(retained == list(range(100)), 'Unexpected missingness design')
    first = PEOPLE if options['qc-order'] == 'variants-then-samples' else retained

    def evaluate(stage, v, people):
        genotypes = [calls[v][i] for i in people if calls[v][i] is not None]
        an = 2 * len(genotypes)
        mac = min(sum(genotypes), an - sum(genotypes))
        frequency[v] = (mac, an)
        failures = []
        maf = Fraction(mac, an)
        maximum = Fraction(options.get('maximum-maf', '0.5'))
        if (not passes(maf, Fraction(options['minimum-maf']), 'maf-comparison')
                or maf > maximum
                or (maf == maximum and options.get('maximum-maf-comparison') == 'lt')):
            failures.append(MAF)
            if stage == 'decision':
                return failures
        if options['hwe-mode'] == 'off':
            return failures
        controls = [calls[v][i] for i in people if i in CONTROLS]
        counts = tuple(controls.count(x) for x in (2, 1, 0))
        p = probability(counts, options['hwe-mode'])
        hwe[stage, v] = (counts, p)
        if not passes(p, Fraction(options['hwe-p']), 'hwe-comparison'):
            failures.append(HWE)
        return failures

    decisions = {v: evaluate('decision', v, first) for v in calls}
    keep = [v for v in calls if not decisions[v]]
    sample_mask = [i for i in PEOPLE if all(calls[v][i] is not None for v in keep)]
    check(sample_mask == retained, 'Missing sample must fail for either filter order')
    if 'maximum-maf' not in options:
        check('common' in keep, 'Common passing control failed')
    final = {v: ';'.join(evaluate('final', v, retained)) for v in keep}
    return retained, decisions, keep, final, frequency, hwe


def table(path):
    with path.open(encoding='utf8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def verify(out, calls, options):
    retained, decisions, keep, final, frequency, hwe = expected(calls, options)
    samples = table(out / 'sample-decisions.tsv')
    check([r['iid'] for r in samples] == [f'S{i}' for i in PEOPLE], 'Sample order changed')
    for i, row in enumerate(samples):
        check(row['retained'] == str(i in retained).lower()
              and row['final_threshold_failure'] == 'false', f'Sample mask differs at S{i}')

    variants = table(out / 'variant-decisions.tsv')
    check([r['variant'] for r in variants] == list(calls), 'Marker order changed')
    for row in variants:
        v = row['variant']
        check(row['retained'] == str(v in keep).lower()
              and row['decision'] == (decisions[v] or ['RETAINED'])[0]
              and row['final_threshold_failures'] == final.get(v, ''), f'Mask differs at {v}')
        check((int(row['frequency_ref_MAC']), int(row['frequency_ref_allele_observations']))
              == frequency[v], f'Allele counts differ at {v}')

    path = out / 'hwe-native.tsv'
    check(path.exists() == bool(hwe), 'Unexpected HWE report availability')
    observed = table(path) if hwe else []
    check([(r['stage'], r['variant']) for r in observed] == list(hwe), 'HWE test roster differs')
    for row in observed:
        key = row['stage'], row['variant']
        counts, p = hwe[key]
        check(tuple(int(row[k]) for k in ('hom_a1', 'het', 'hom_a2')) == counts
              and isclose(float(row['p']), float(p), rel_tol=2e-12), f'HWE differs at {key}')

    failures = {v: reason for v, reason in final.items() if reason}
    actual = table(out / 'final-threshold-violations.tsv')
    check(sorted((r['kind'], r['id1'], r['criteria']) for r in actual)
          == sorted(('variant', v, why) for v, why in failures.items()), 'Final violations differ')
    if failures:
        warnings = (out / 'WARNINGS.md').read_text(encoding='utf8')
        check('final-threshold-violations.tsv' in warnings, 'Missing final QC warning')
    for suffix, ids in [('bim', keep), ('fam', [f'S{i}' for i in retained])]:
        lines = (out / f'genotypes.{suffix}').read_text(encoding='utf8').splitlines()
        check([line.split()[1] for line in lines] == ids, f'Exported {suffix} IDs differ')
    check((out / 'genotypes.bed').read_bytes() == packed(
        [calls[v][i] for i in retained] for v in keep), 'Exported genotypes differ')

    return dict(decision_markers=len(decisions), final_markers=len(keep), hwe_tests=len(hwe),
                retained_samples=len(retained), excluded={v: d[0] for v, d in decisions.items() if d},
                final_violations=failures)


def execute(args, root, name, changes):
    out = root / name
    options = {
        'task': 'qc', 'engine': 'native', 'bfile': str(root / 'panel'),
        'samples': str(root / 'samples.tsv'), 'out': str(out), 'genome-build': 'GRCh38',
        'chromosome-scope': 'autosomes', 'unresolved-alleles': 'error',
        'qc-order': 'variants-then-samples', 'maximum-sample-missing': '0',
        'maximum-variant-missing': '1', 'minimum-maf': '0.01', 'minimum-mac': '0',
        'frequency-population': 'all', 'hwe-mode': 'midp', 'hwe-p': '0.5',
        'hwe-population': 'controls', 'hwe-founders': 'all', 'hwe-unreportable': 'error',
        'final-check': 'warn', **changes,
    }
    if options['hwe-mode'] == 'off':
        options = {k: v for k, v in options.items() if k == 'hwe-mode' or not k.startswith('hwe-')}
    cmd = [args.java, '-jar', args.jar, 'plink-tools']
    for k, v in options.items():
        cmd.extend(['--' + k, v])
    cmd.extend(['--no-config', '--no-log'])
    proc = subprocess.run(cmd, cwd=root, capture_output=True, timeout=120)
    if proc.returncode:
        warning = out / 'WARNINGS.md'
        detail = warning.read_text(encoding='utf8')[:900] if warning.is_file() else ''
        raise RuntimeError(f'{name}: exit {proc.returncode}, {proc.stderr[-900:]!r} {detail}')
    return out, options


def run(args, root, calls, name, changes):
    out, options = execute(args, root, name, changes)
    try:
        return verify(out, calls, options)
    except ValueError as error:
        raise ValueError(f'{name}: {error}') from error


def spark_grid(args, root):
    """R039 cutoffs. Use all samples for exact HWE as a synthetic analysis choice."""
    people = range(100)
    calls = {}
    expected_reasons = {}
    for aa in range(101):
        for het in range(101 - aa):
            bb = 100 - aa - het
            key = f'g{aa}_{het}_{bb}'
            calls[key] = [2] * aa + [1] * het + [0] * bb
            if 100 * min(2 * aa + het, 2 * bb + het) <= 200:
                expected_reasons[key] = MAF
            elif probability((aa, het, bb), 'exact') <= Fraction(1, 1_000_000):
                expected_reasons[key] = HWE
            else:
                expected_reasons[key] = 'RETAINED'
    for missing in (4, 5, 6):
        key = f'missing_{missing}'
        calls[key] = [None] * missing + ([0, 1, 1, 2] * 25)[missing:]
        expected_reasons[key] = 'RETAINED' if missing < 5 else 'VARIANT_MISSINGNESS'
    root.mkdir()
    write_panel(root, calls, people)
    options = {
        'maximum-sample-missing': '1', 'maximum-variant-missing': '0.05',
        'variant-missing-comparison': 'lt', 'minimum-maf': '0.01', 'maf-comparison': 'gt',
        'hwe-mode': 'exact', 'hwe-p': '1e-6', 'hwe-comparison': 'gt',
        'hwe-population': 'all', 'final-check': 'fail',
    }
    out, _ = execute(args, root, 'spark', options)
    rows = table(out / 'variant-decisions.tsv')
    check([r['variant'] for r in rows] == list(calls), 'SPARK grid marker order differs')
    for row in rows:
        key = row['variant']
        reason = expected_reasons[key]
        check(row['decision'] == reason and row['retained'] == str(reason == 'RETAINED').lower()
              and not row['final_threshold_failures'], f'SPARK grid mismatch at {key}')
    keep = [v for v in calls if expected_reasons[v] == 'RETAINED']
    check((out / 'genotypes.bed').read_bytes() == packed(calls[v] for v in keep), 'SPARK BED changed')
    check(len(table(out / 'sample-decisions.tsv')) == 100, 'SPARK roster incomplete')
    return dict(samples=len(people), complete_genotype_tables=5151, checked=len(calls),
                missing_count_controls=[4, 5, 6], options=options,
                totals={k: list(expected_reasons.values()).count(k) for k in sorted(set(expected_reasons.values()))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', required=True)
    parser.add_argument('--jar', required=True, type=Path)
    parser.add_argument('--report', required=True, type=Path)
    args = parser.parse_args()
    check(not args.report.exists(), 'Choose a new report filename')
    args.jar = args.jar.resolve(strict=True)
    java = shutil.which(args.java)
    check(java, 'Supply an accessible Java executable')
    args.java = Path(java).resolve()

    calls = panel()
    cases = {'defaults': {}}
    for maf in ('ge', 'gt'):
        for hwe in ('ge', 'gt'):
            cases[f'maf_{maf}_hwe_{hwe}'] = {'maf-comparison': maf, 'hwe-comparison': hwe}
    strict = cases['maf_gt_hwe_gt']
    cases['samples_first'] = {**strict, 'qc-order': 'samples-then-variants'}
    cases['exact'] = {**strict, 'hwe-mode': 'exact', 'hwe-p': '0.05'}
    cases['p243_cutoffs'] = {**strict, 'hwe-p': '1e-4'}
    cases['p176_rare_cutoff'] = {'minimum-maf': '0', 'maximum-maf': '0.01',
                                 'maximum-maf-comparison': 'lt', 'hwe-mode': 'off'}
    with tempfile.TemporaryDirectory(prefix='qc-bounds-', dir=Path.cwd()) as folder:
        root = Path(folder)
        write_panel(root, calls)
        spark = spark_grid(args, root / 'grid')
        results = {name: run(args, root, calls, name, changes) for name, changes in cases.items()}
    check(results['defaults'] == results['maf_ge_hwe_ge'], 'Default QC behavior changed')
    check(results['maf_gt_hwe_gt']['final_violations'] == {
        'to_maf': MAF, 'to_hwe': HWE, 'to_both': MAF + ';' + HWE,
    }, 'Fixture did not exercise all final cutoff combinations')
    check(not results['samples_first']['final_violations'], 'Unexpected sample-first failure')
    check(results['p176_rare_cutoff']['final_violations'] == {'below_maf': MAF},
          'Rare marker did not reach the strict upper bound')
    check(results['p243_cutoffs']['excluded'].get('below_hwe') == HWE,
          'Marker did not fall below the study mid-P cutoff')
    report = dict(synthetic=True, r039_grid=spark, samples=len(PEOPLE), controls=len(CONTROLS), markers=list(calls),
                  default_fixture=dict(maf='0.01', hwe='midp', p='0.5', order='variants-then-samples'),
                  overrides=cases, cases=results,
                  checked={k: sum(r[k] for r in results.values())
                           for k in ('decision_markers', 'final_markers', 'hwe_tests')})
    with args.report.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write('\n')
    print(report['checked'])


if __name__ == '__main__':
    main()
