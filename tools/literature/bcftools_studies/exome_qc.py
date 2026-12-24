#!/usr/bin/env python3
"""Standalone reference check for two DeepRVAT exome filtering policies."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


def check(cond, item):
    if not cond:
        raise ValueError(item)


def generate(directory):
    """100 sites and 100 diploid samples. Both missingness thresholds straddle 10%."""
    names = [f's{i:02}' for i in range(100)]
    header = [
        '##fileformat=VCFv4.2', '##contig=<ID=1,length=10000>',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(names)]
    rows = []
    rr, het, hom = '0/0:20:20,0', '1/0:20:10,10', '1|1:20:0,20'
    for p in range(1, 101):
        a = [rr]*100
        a[0] = het
        alt = 'G' if p % 2 else 'AC'
        if p <= 8:
            a[0] = '0/1:20:' + ['20,3','10,2','19,3','10,1','17,3','17,2','0,3','0,0'][p-1]
        if p == 9:
            a[:2] = [hom, '0/1:20:19,1']
        if p == 10:
            a[0] = hom
        if p == 11:
            a[0] = rr
        if p in (12, 13, 14):
            a[30:30+p-3] = ['./.:.:.']*(p-3)
        if p in (15, 16, 17, 18):
            a[0] = f'0|1:{[6,9,7,10][p-15]}:3,3'
            a[2] = '0/0:5:5,0'
        if p in (19, 20, 21):
            a[1:p-9] = ['0/0:9:9,0']*(p-10)
        if p in (22, 23, 24):
            a[:p-12] = [hom]*(p-12)
        if p == 25:
            a[0] = '0/1:.:5,7'
        if p == 26:
            a[0] = '0/1:19:.'
        if p == 27:
            a[1] = '1/.:15:0,15'
        if p == 28:
            a[:3] = ['0|.:12:12,0', '.|1:14:0,14', het]
        if p == 29:
            a[0] = '0/1:30:100,1'
            a[2] = het
        if p >= 31:
            for i in range(1, p % 27 + 1):
                a[i] = hom if i % 7 == 0 else het
        if 41 <= p <= 49:
            a[97] = './.:.:.'
        if 41 <= p <= 50:
            a[98] = './.:.:.'
        if 41 <= p <= 51:
            a[99] = './.:.:.'
        rows.append('\t'.join(['1', str(p), 'v'+str(p), 'A', alt, '.', 'PASS', '.', 'GT:DP:AD', *a]))
    for f, subset in [('all', rows), ('a', rows[:45]), ('b', rows[45:])]:
        (directory/(f+'.vcf')).write_bytes(('\n'.join(header+subset)+'\n').encode())
    (directory/'paths.txt').write_text('a.vcf\nb.vcf\n')
    return names, rows


def upstream(exe, plugins, qc_file, work):
    names, rows = generate(work)
    env = dict(os.environ, BCFTOOLS_PLUGINS=str(plugins))
    def bcf(*args):
        return subprocess.check_output([str(exe), *args], env=env, cwd=work, text=True)
    version = bcf('--version').splitlines()[:2]
    check(version[0] == 'bcftools 1.10.2', version)
    check(hashlib.sha256(qc_file.read_bytes()).hexdigest() ==
          'bf500676706abd74e4d68844c3976da43fd7add77e8bc87a57782ee02d38a2ed', 'QC revision')
    rules = qc_file.read_text().split('rule ')
    def expr(label):
        part = next(r for r in rules if r.startswith('qc_'+label+':'))
        return re.search(r"""--(?:include|exclude) (['"])(.*?)\1""", part)[2]
    bcf('view', '-Ob', '-o', 'calls.bcf', 'all.vcf')
    bcf('+fill-tags', '-Ob', '-o', 'tagged.bcf', 'calls.bcf', '--', '--tags', 'HWE')
    data = {'version': version}
    for key, flag in [('allelic_imbalance', '-e'), ('varmiss', '-i'), ('hwe', '-i'), ('read_depth', '-i')]:
        fmt = r'[%POS\t%SAMPLE\n]' if key == 'read_depth' else r'%POS\n'
        file = 'tagged.bcf' if key == 'hwe' else 'calls.bcf'
        data[key] = bcf('query', '-f', fmt, flag, expr(key), file).splitlines()
    data['hwe_values'] = bcf('query', '-f', r'%INFO/HWE\n', 'tagged.bcf').splitlines()
    records = [line.split('\t') for line in bcf('+smpl-stats', 'calls.bcf').splitlines()]
    data['sample_missing'] = {line[1]: int(line[11]) for line in records if line[0] == 'FLT0'}
    data['denominator'] = next(int(line[1]) for line in records if line[0] == 'SITE0')
    check(len(data['sample_missing']) == len(names) and len(data['hwe_values']) == len(rows), 'Short reference')
    return data


def read_table(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def output(path):
    with gzip.open(path/'variants.vcf.gz', 'rt') as stream:
        data = (s.rstrip().split('\t') for s in stream if not s.startswith('##'))
        samples = next(data)[9:]
        return samples, list(data)


def call(args, work, label, policy, mode, path, balance=None):
    folder = work/label
    cmd = [args.java, '-jar', args.jar, 'bcftools-study', '--method', 'exome-qc',
           '--version', '1.10.2', '--build', 'GRCh38', '--policy', policy, '--withdrawals', 'none',
           mode, path, '--out', folder, '--no-config', '--no-log']
    if balance:
        cmd.extend(['--balance', balance])
    subprocess.run(cmd, cwd=work, check=True)
    return folder


def read_calls(row):
    fmt = row[8].split(':')
    calls = []
    for sample in row[9:]:
        fields = dict(zip(fmt, sample.split(':')))
        dp, ad = fields['DP'], fields['AD']
        r, a = (None, None) if ad == '.' else map(int, ad.split(','))
        calls.append((fields['GT'], int(dp) if dp != '.' else None, r, a))
    return calls


def compare_gt(row, source, selected, masked):
    check(row[:5] == source[:5] and row[8] == 'GT:DP:AD', 'Variant or output FORMAT')
    ac = an = 0
    expected = []
    for i, (gt, dp, r, a) in enumerate(read_calls(source)):
        if i not in selected:
            continue
        if i in masked or '.' in gt:
            gt = './.'
        else:
            an += 2
            ac += gt.count('1')
        expected.append(gt+':'+(str(dp) if dp is not None else '.')+':'+
                        (f'{r},{a}' if r is not None else '.,.'))
    check(row[9:] == expected, ('Retained call projection', row[0], row[1]))
    check(row[7] == f'AC={ac};AN={an}', 'Recalculated AC/AN')


def release(args, work, original, names, lines):
    dest = call(args, work, 'release', 'deeprvat-1.0.0', '--inputs', 'paths.txt')
    control = json.loads(original.read_text())
    check(control['version'] == ['bcftools 1.10.2', 'Using htslib 1.10.2'], 'Wrong version')
    sites = read_table(dest/'sites.tsv.gz')
    samples = read_table(dest/'samples.tsv')
    masks = read_table(dest/'excluded-calls.tsv.gz')
    check(len(sites) == len(lines) == len(control['hwe_values']), 'Release sites')
    check([s['sample'] for s in samples] == names, 'Sample order')
    check([s['pos']+'\t'+s['sample'] for s in masks] == control['read_depth'], 'Depth masks')
    reasons = {'allelic_imbalance': 'BALANCE', 'hwe': 'HWE', 'varmiss': 'SITE_MISSING'}
    for k, flag in reasons.items():
        check([s['pos'] for s in sites if flag in s['reasons'].split(',')] == control[k], (k, control[k]))
    for site, p in zip(sites, control['hwe_values']):
        # bcftools query renders a Float with six significant figures.
        check(math.isclose(float(site['hwe_p']), float(p), rel_tol=5.1e-6), ('HWE', site['pos'], p, site['hwe_p']))
    check({s['sample']: int(s['missing']) for s in samples} == control['sample_missing'], 'Individual missing')
    check(all(int(s['denominator']) == control['denominator'] for s in samples), 'Denominator')
    ids, rows = output(dest)
    keep = {i for i, s in enumerate(names) if control['sample_missing'][s]*10 < control['denominator']}
    check(ids == [s for i, s in enumerate(names) if i in keep], 'Missingness cutoff')
    fail = set().union(*(control[k] for k in reasons))
    source = [s.split('\t') for s in lines if s.split('\t')[1] not in fail]
    check(len(source) == len(rows), 'Release rows')
    for row, raw in zip(rows, source):
        masked = {i for i, name in enumerate(names) if raw[1]+'\t'+name in control['read_depth']}
        compare_gt(row, raw, keep, masked)
    return dict(sites=len(sites), retained=len(rows), samples=len(ids), hwe_matches=len(sites),
                masks=len(masks), excluded={k: len(control[k]) for k in reasons},
                projected_genotypes=len(rows)*len(ids))


def exact_hwe(dosages):
    # Independent arbitrary-precision enumeration of conditional genotype masses.
    n = len(dosages)
    r = sum(dosages)
    r = min(r, 2*n-r)
    def mass(h):
        m = (r-h)//2
        return math.comb(n, h)*math.comb(n-h, m)*(2**h)
    boundary = mass(dosages.count(1))
    values = [mass(h) for h in range(r % 2, r+1, 2)]
    return sum(m for m in values if m <= boundary)/sum(values)


def paper(args, work, names, lines, balance):
    dest = call(args, work, balance, 'p154-paper', '--input', 'all.vcf', balance)
    audit = read_table(dest/'sites.tsv.gz')
    samples = read_table(dest/'samples.tsv')
    expected = []
    missing = [0]*len(names)
    for text in lines:
        raw = text.split('\t')
        calls = read_calls(raw)
        snp = len(raw[3]) == len(raw[4]) == 1
        masks = {i for i, (gt, dp, _, _) in enumerate(calls) if '.' not in gt and
                 (dp is None or dp < (7 if snp else 10))}
        valid = {i for i, (gt, *_) in enumerate(calls) if i not in masks and '.' not in gt}
        ratio = [(a, a+r if balance == 'alt-total' else r) for i, (gt, _, r, a) in enumerate(calls)
                 if i in valid and gt.count('1') == 1 and r is not None]
        dosages = [calls[i][0].count('1') for i in valid]
        p = exact_hwe(dosages)
        ab = 2 in dosages or any(a*100 > d*(15 if snp else 10) for a,d in ratio)
        passing = len(valid)*10 > len(names)*9 and ab and p > 1e-15
        if passing:
            for i in range(len(names)):
                missing[i] += i not in valid
        expected.append((raw, masks, passing))
    den = sum(s for _,_,s in expected)
    keep = {i for i,m in enumerate(missing) if 10*m <= den}
    check([int(s['missing']) for s in samples] == missing and all(int(s['denominator']) == den for s in samples),
          'Paper sample counts')
    ids, rows = output(dest)
    check(ids == [s for i,s in enumerate(names) if i in keep], 'Paper sample boundary')
    check(len(audit) == len(expected), 'Paper site count')
    passing = []
    for site,(raw, masks, initial) in zip(audit, expected):
        covered = sum((dp or 0) >= 10 for i, (_,dp,_,_) in enumerate(read_calls(raw)) if i in keep)
        check(int(site['covered']) == covered, 'Coverage numerator')
        passed = initial and 10*covered >= 9*len(keep)
        check((site['status'] == 'PASS') == passed, (balance, site['pos'], site['reasons']))
        if passed:
            passing.append((raw,masks))
    check(len(rows) == len(passing), 'Paper output count')
    for row,(raw,masks) in zip(rows,passing):
        compare_gt(row, raw, keep, masks)
    return dict(sites=len(audit), retained=len(rows), samples=len(ids), initial_sites=den,
                projected_genotypes=len(rows)*len(ids))


def public_wes(args, work):
    raw = args.wes.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == '182307375f922a846e0732b2bde9959d5e45f9bf08a2c29caaab7dd2b854d106',
          'Expected the pinned public WES control')
    header, eligible = [], []
    for line in gzip.decompress(raw).decode().splitlines():
        if line.startswith('#'):
            header.append(line)
            continue
        f = line.split('\t')
        if not re.fullmatch(r'chr([1-9]|1[0-9]|2[0-2])', f[0]) or f[6] != 'PASS':
            continue
        ref, alt = f[3:5]
        if not (re.fullmatch('[ACGT]+',ref) and re.fullmatch('[ACGT]+',alt)):
            continue
        if min(len(ref),len(alt)) != 1 or len(ref) != len(alt) and ref[0] != alt[0]:
            continue
        eligible.append(f)
    check(len(eligible) == 28948, 'WES eligibility')
    with gzip.open(work/'subset.vcf.gz','wt') as f:
        f.write('\n'.join(header)+'\n')
        for fields in eligible:
            f.write('\t'.join(fields)+'\n')
    report = {}
    for policy, balance in [('p154-paper', 'alt-total'), ('deeprvat-1.0.0', None)]:
        dest = call(args, work, policy, policy, '--input', 'subset.vcf.gz', balance)
        audit = read_table(dest/'sites.tsv.gz')
        names, rows = output(dest)
        check(len(audit) == len(eligible) and len(names) == 1, 'Expected a single public test genome')
        passed, low_depth = 0, 0
        for record, site in zip(eligible, audit):
            gt, dp, r, a = read_calls(record)[0]
            snp = len(record[3]) == len(record[4])
            het = gt.count('1') == 1
            if balance:
                keep = dp >= 10 and (gt == '1/1' or het and a*100 > (r+a)*(15 if snp else 10))
                mask = dp < (7 if snp else 10)
            else:
                keep = not het or a*100 > r*(15 if snp else 20)
                mask = '1' in gt and dp < (7 if snp else 10)
            check((site['status'] == 'PASS') == keep and int(site['depth_masks']) == int(mask),
                  ('WES comparison', policy, site['chrom'], site['pos'], site['reasons']))
            low_depth += mask
            if keep:
                compare_gt(rows[passed], record, {0}, {0} if mask else set())
                passed += 1
        check(passed == len(rows), 'WES retained row count')
        report[policy] = dict(eligible=len(eligible), retained=passed, depth_masks=low_depth)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bcftools', type=Path)
    parser.add_argument('--plugins', type=Path)
    parser.add_argument('--qc', type=Path)
    parser.add_argument('--control', type=Path, required=True)
    parser.add_argument('--jar', type=Path)
    parser.add_argument('--java', default='java')
    parser.add_argument('--wes', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.bcftools:
        check(args.plugins and args.qc, 'Supply --plugins and --qc')
        with tempfile.TemporaryDirectory() as d:
            original = upstream(args.bcftools.resolve(), args.plugins.resolve(), args.qc, Path(d))
        with args.control.open('x') as f:
            json.dump(original, f)
    if args.jar:
        check(args.wes and args.out, 'Supply --wes and --out')
        args.jar = args.jar.resolve()
        with tempfile.TemporaryDirectory() as d:
            work = Path(d)
            names, lines = generate(work)
            result = {'release': release(args, work, args.control, names, lines)}
            for b in ['alt-total', 'alt-ref']:
                result[b] = paper(args, work, names, lines, b)
            result['wes'] = public_wes(args, work)
        with args.out.open('x') as f:
            json.dump(result, f, indent=2)
    elif not args.bcftools:
        parser.error('Supply --jar or --bcftools')
