#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native autosomal hard-call QC with two pinned PLINK releases and integer truth."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify_plink_qc as reference
from verify_plink_qc import install_plink, sha, table


def require(ok, message):
    if not ok:
        raise ValueError(message)


def run(root, args):
    result = subprocess.run(list(map(str, args)), cwd=root, capture_output=True, timeout=600)
    if result.returncode:
        raise RuntimeError(f"{args[0]} failed ({result.returncode}): "
                           f"{result.stdout[-400:]!r} {result.stderr[-1200:]!r}")


def packaged(root, args, options):
    out = Path(options['out'])
    recipe = root / (out.name + '.json')
    recipe.write_text(json.dumps(options, ensure_ascii=False), encoding='utf8')
    try:
        run(root, [args.java, '-jar', args.jar, 'plink-tools', '--options-file', recipe,
                   '--no-config', '--no-log'])
    except RuntimeError as error:
        warnings = out / 'WARNINGS.md'
        detail = warnings.read_text(encoding='utf8')[:900] if warnings.is_file() else ''
        raise RuntimeError(f"{out.name}: {error} {detail}") from error
    return out


def compare_panel(root, args, name, design, changes):
    """Check all calls against the same source A1 counts, allowing upstream allele flips."""
    baseline = None
    checked = {}
    for engine in ('native', 'plink1', 'plink2'):
        options = reference.policy(args.home, design, engine, root / f'{name}-{engine}')
        options.update(changes)
        if engine == 'native':
            del options['home']
        expected = reference.independent(design, options)
        out = packaged(root, args, options)
        # Reuses an exact integer HWE enumeration, including the full tied mid-P mass.
        # This also verifies FAM, BIM, retained dimensions and every packed genotype.
        checked[engine] = reference.verify_output(out, design, options, expected)
        samples = table(out / 'sample-decisions.tsv')
        variants = table(out / 'variant-decisions.tsv')
        fields = ('retained', 'decision', 'decision_missing', 'decision_opportunities',
                  'final_missing', 'final_opportunities')
        signature = [
            [tuple(row[k] for k in ('fid', 'iid', *fields, 'final_threshold_failure')) for row in samples],
            [tuple(row[k] for k in ('variant', *fields, 'frequency_ref_allele_observations',
                                     'frequency_ref_MAC', 'hwe_ref_called', 'final_threshold_failures'))
             for row in variants],
        ]
        if engine == 'native':
            baseline = signature
            # Native output carries more precision than original printed HWE reports.
            for v, row in enumerate(variants):
                observed = expected['final_hwe'].get(v, expected['hwe_at'].get(v))
                if observed and observed['n']:
                    target = float(observed[options['hwe-mode']])
                    require(math.isclose(float(row['hwe_raw_p']), target, rel_tol=2e-12),
                            f"{name}: HWE differs at marker {v}")
            actual = [line.split() for line in (out / 'genotypes.bim').read_text(encoding='utf8').splitlines()]
            require(actual == [design['variants'][v] for v in expected['variants']],
                    f"{name}: native BIM order or coding changed")
        else:
            require(signature == baseline, f"{name}: {engine} and native decisions differ")
    require(checked['native'] == checked['plink1'] == checked['plink2'], f'{name}: QC totals differ')
    for file, digest in design['source_sha256'].items():
        require(sha(Path(design['prefix']).parent / file) == digest, f'{name}: source changed')
    return dict(**checked['native'], engines=list(checked), options=changes,
                inputs=design['source_sha256'], frozen_design_sha256=design['frozen_design_sha256'])


def chrom_reference(root, args, engine, chrom):
    """Use unrounded integer counts from the original --missing report."""
    exe = args.home / install_plink.LOCK['engines'][engine]['executable']
    prefix = f'{engine}-chr{chrom}'
    command = [exe, '--bfile', 'panel', '--threads', '1', '--memory',
               '128' if engine == 'plink1' else '640', '--missing', '--out', prefix]
    if chrom:
        command.extend(['--chr', chrom])
    run(root, command)
    report = root / (prefix + ('.imiss' if engine == 'plink1' else '.smiss'))
    result = {}
    with report.open(encoding='utf8') as stream:
        header = next(stream).strip().lstrip('#').split()
        for line in stream:
            row = dict(zip(header, line.split(), strict=True))
            key = (row['FID'], row['IID'])
            require(key not in result, f'{engine}: repeated sample')
            result[key] = (int(row['N_MISS' if engine == 'plink1' else 'MISSING_CT']),
                           int(row['N_GENO' if engine == 'plink1' else 'OBS_CT']))
    return result


def chromosomes(root, args):
    """Ten variants on each of two chromosomes. One missing call is exactly the chromosome cutoff."""
    ids = [('F' + str(i), 'S' + str(i)) for i in range(12)]
    missing = ({0, 1}, {2}, {11, 12}, {3, 4, 13}, {7, 19})
    fam = [f'{fid} {iid} 0 0 1 -9' for fid, iid in ids]
    bim = [f'{1 + j // 10} V{j} 0 {100 + j} A C' for j in range(20)]
    (root / 'panel.fam').write_text('\n'.join(fam) + '\n', encoding='ascii')
    (root / 'panel.bim').write_text('\n'.join(bim) + '\n', encoding='ascii')
    cohort = ['fid\tiid\tinclude\tgroup', *(f'{f}\t{i}\tyes\tunassigned' for f, i in ids)]
    (root / 'panel.tsv').write_text('\n'.join(cohort) + '\n', encoding='ascii')
    bed = bytearray(b'\x6c\x1b\x01')
    for j in range(20):
        calls = [1 if i < len(missing) and j in missing[i] else (0, 2, 3)[(i+j) % 3]
                 for i in range(len(ids))]
        for k in range(0, len(ids), 4):
            bed.append(sum(v << (2 * i) for i, v in enumerate(calls[k:k+4])))
    (root / 'panel.bed').write_bytes(bed)

    counts = {}
    for c in (0, 1, 2):
        counts[c] = chrom_reference(root, args, 'plink1', c)
        require(counts[c] == chrom_reference(root, args, 'plink2', c), f'PLINK counts differ on {c}')
        require(set(counts[c]) == set(ids), f'Incomplete sample roster on {c}')
    expected = [key for key in ids if all(10 * counts[c][key][0] <= counts[c][key][1] for c in counts)]
    require(expected == [k for i, k in enumerate(ids) if i not in (0, 2, 3)],
            'Unexpected boundary cases in two-chromosome control')
    design = dict(prefix=str(root / 'panel'), samples=str(root / 'panel.tsv'))
    options = reference.policy(args.home, design, 'native', root / 'chromosome-qc')
    del options['home']
    options = {k: v for k, v in options.items() if not k.startswith('hwe-')}
    options.update({'maximum-chromosome-sample-missing': '.1', 'hwe-mode': 'off',
                    'minimum-mac': '0', 'minimum-maf': '0', 'maximum-variant-missing': '1'})
    out = packaged(root, args, options)
    samples = table(out / 'sample-decisions.tsv')
    require([(r['fid'], r['iid']) for r in samples] == ids, 'Sample order changed')
    require([(r['fid'], r['iid']) for r in samples if r['retained'] == 'true'] == expected,
            'Combined sample exclusions differ')
    for key, row in zip(ids, samples, strict=True):
        require((int(row['decision_missing']), int(row['decision_opportunities'])) == counts[0][key],
                'Whole-panel missingness differs')
    audit = table(out / 'chromosome-missingness.tsv')
    expected_rows = {}
    for stage, roster in [('decision', ids), ('final', expected)]:
        for c in (1, 2):
            for key in roster:
                n, total = counts[c][key]
                expected_rows[stage, c, *key] = (n, total, str(10*n > total).lower())
    actual = {(r['stage'], int(r['chromosome']), r['fid'], r['iid']):
              (int(r['missing']), int(r['opportunities']), r['failed']) for r in audit}
    require(len(audit) == len(actual) and actual == expected_rows, 'Per-chromosome missingness differs')
    return dict(engines=['native', 'plink1', 'plink2'], panel_sha256=sha(root / 'panel.bed'),
                samples=len(ids), retained_samples=len(expected), chromosomes=2,
                chromosome_rows=len(audit), threshold='0.1')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', required=True)
    for key in ('jar', 'home', 'report'):
        parser.add_argument('--' + key, required=True, type=Path)
    args = parser.parse_args()
    require(__debug__, 'Run without -O to enable all independent fixture assertions')
    require(not args.report.exists(), 'Supply a new report filename')
    args.home = args.home.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    require(not args.report.resolve().is_relative_to(args.home), 'Keep reports outside the sealed runtime')
    java = shutil.which(args.java)
    require(java, 'Supply an accessible Java executable')
    args.java = Path(java).resolve()

    def hashes():
        require(install_plink.available(args.home), 'Restore the sealed PLINK runtime before validation')
        return dict(jar_sha256=sha(args.jar), verifier_sha256=sha(__file__),
                    generator_sha256=sha(reference.__file__), lock_sha256=sha(install_plink.LOCK_PATH),
                    installer_sha256=sha(install_plink.__file__))

    before = hashes()
    with tempfile.TemporaryDirectory(prefix='native-plink-qc-') as tmp:
        root = Path(tmp).resolve()
        base = reference.fixture(root / 'base')
        order = reference.fixture(root / 'order', order=True)
        cases = {}
        for name, design, changes in [
            ('exact_controls', base, {}),
            ('midp_controls', base, {'hwe-mode': 'midp'}),
            ('midp_founders', base, {'frequency-population': 'founders', 'hwe-mode': 'midp',
                                     'hwe-founders': 'founders'}),
            ('samples_first', order, {}),
            ('variants_first', order, {'qc-order': 'variants-then-samples'}),
        ]:
            cases[name] = compare_panel(root, args, name, design, changes)
        require(cases['samples_first']['retained_samples'] != cases['variants_first']['retained_samples'],
                'Order contrast did not change sample selection')
        cases['chromosomes'] = chromosomes(root, args)
    require(hashes() == before, 'Verifier inputs changed')
    with args.report.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(dict(**before, synthetic=True, cases=cases), stream, indent=2, sort_keys=True)
        stream.write('\n')
    print({name: row['retained_samples'] for name, row in cases.items()})


if __name__ == '__main__':
    main()
