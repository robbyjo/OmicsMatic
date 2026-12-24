#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check PLINK 2 HWE policy settings against integer probabilities and Java QC."""
import argparse
import json
from pathlib import Path
import tempfile

from compare import install_plink, packaged, reference, require, sha, table


def hwe_policies(root, args):
    """Vary sample size and deviation in both directions, holding frequency constant."""
    size = 128
    prefix = root / 'hwe'
    ids = [f'P{i}' for i in range(size)]
    prefix.with_suffix('.fam').write_text(''.join(f'F {i} 0 0 1 -9\n' for i in ids), encoding='ascii')
    prefix.with_suffix('.tsv').write_text('fid\tiid\tinclude\tgroup\n' +
                                         ''.join(f'F\t{i}\tyes\tcontrol\n' for i in ids), encoding='ascii')
    bed = bytearray(b'\x6c\x1b\x01')
    variants, truth = [], {}
    for n in (32, 64, 96, size):
        for het in range(0, n + 1, 2):
            hom = (n - het) // 2
            key = f'n{n}h{het}'
            truth[key] = reference.hwe_counts([0] * hom + [1] * het + [2] * hom)
            variants.append(f'1 {key} 0 {len(variants)+1} A C\n')
            calls = [0]*hom + [2]*het + [3]*hom + [1]*(size-n)
            for i in range(0, size, 4):
                bed.append(sum(v << (2*j) for j, v in enumerate(calls[i:i+4])))
    prefix.with_suffix('.bed').write_bytes(bed)
    prefix.with_suffix('.bim').write_text(''.join(variants), encoding='ascii')
    design = dict(prefix=str(prefix), samples=str(prefix.with_suffix('.tsv')))
    totals = {}
    for mode, keep, k in [('exact', False, 0), ('exact', False, 0.01), ('midp', True, 0.01)]:
        name = f'{mode}-k{k}'
        expected = {key for key, test in truth.items()
                    if (keep and not test['excess']) or float(test[mode]) >= 0.001 * 10**(-k * test['n'])}
        for engine in ['native', 'plink2']:
            options = reference.policy(args.home, design, engine, root / f'{name}-{engine}')
            if engine == 'native':
                del options['home']
            options.update({'maximum-sample-missing': '1', 'maximum-variant-missing': '1',
                            'hwe-p': '0.001', 'hwe-mode': mode, 'hwe-k': str(k),
                            'hwe-keep-fewhet': 'yes' if keep else 'no'})
            out = packaged(root, args, options)
            rows = table(out / 'variant-decisions.tsv')
            actual = {r['variant'] for r in rows if r['retained'] == 'true'}
            require(len(rows) == len(truth) and actual == expected,
                    f'{engine} {name} HWE decisions differ at {sorted(actual ^ expected)[:8]}')
        totals[name] = dict(keep_fewhet=keep, retained=len(expected))
    require(len({v['retained'] for v in totals.values()}) == len(totals), 'HWE cases did not differ')
    return dict(samples=size, variants=len(truth), p=0.001, cases=totals,
                engines=['native', 'plink2'], panel_sha256=sha(prefix.with_suffix('.bed')))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', default='java')
    parser.add_argument('--home', type=Path, required=True)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    args.home = args.home.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    require(not args.report.resolve().is_relative_to(args.home), 'Keep results outside the runtime')
    require(install_plink.available(args.home), 'Restore the pinned runtime before comparison')
    before = sha(args.jar)
    with tempfile.TemporaryDirectory(prefix='plink-hwe-') as tmp:
        result = hwe_policies(Path(tmp), args)
    require(before == sha(args.jar) and install_plink.available(args.home), 'Comparison input changed')
    result.update(jar_sha256=before, synthetic=True, verifier_sha256=sha(__file__))
    with args.report.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write('\n')
    print(result['cases'])


if __name__ == '__main__':
    main()
