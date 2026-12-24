#!/usr/bin/env python3
"""Check native human genotype merging against BCFtools 1.9. Synthetic inputs only."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile


def digest(path):
    with path.open('rb') as source:
        sha = hashlib.sha256()
        for block in iter(lambda: source.read(65536), b''):
            sha.update(block)
        return sha.hexdigest()


def require(test, details):
    if not test:
        raise ValueError(details)


def inputs(work):
    header = ('##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n'
              '##contig=<ID=2,length=100000>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    index = []
    panel = [header]
    for group in range(3):
        lines = [header + '\tFORMAT\t' + '\t'.join(f'g{group}_{i}' for i in range(4))]
        for chrom in '12':
            for pos in range(1, 385):
                case = pos % 12
                if case == 1 and group or case == 2 and group == 0 or case == 3 and group == 2:
                    continue
                ref, alt = {
                    4: ('A', ('C', 'G', 'T')[group]),
                    5: ('C', ('A,G', 'G,A', 'A,G')[group]),
                    6: ('T', 'TGA'),
                    7: ('TA', 'T'),
                    8: ('A', ('AC', 'ATT', 'AC')[group]),
                    9: ('T', 'C,A'),
                    10: ('G', ('A', 'T,A', 'C')[group]),
                }.get(case, ('A', 'G'))
                calls = ['0/0', '1|0', '0|1', '1/1', './.', '0/.', '.|1', '1/0', '1', '0']
                if ',' in alt:
                    calls += ['1/2', '2|1', '2/2', '2/.']
                row = [chrom, str(pos), f'x{group}_{chrom}_{pos}', ref, alt, str(10+group),
                       'PASS', '.', 'GT:DP']
                for j in range(4):
                    gt = calls[(pos*13 + int(chrom) + group*5 + j) % len(calls)]
                    if pos % 37 == 0:
                        gt = './.'
                    elif pos % 31 == 0:
                        gt = '0/0'
                    row.append(gt + ':13')
                lines.append('\t'.join(row))
                if group == 0:
                    panel.append('\t'.join([chrom, str(pos), f'rs{chrom}{pos:04}', ref,
                                            alt.split(',')[0], '.', 'PASS', '.']))
        f = work / f'cohort{group}.vcf'
        f.write_bytes(('\n'.join(lines) + '\n').encode())
        index.append(f.name)
    (work / 'paths.txt').write_bytes(('\n'.join(index) + '\n').encode())
    (work / 'db.vcf').write_bytes(('\n'.join(panel) + '\n').encode())
    return index


def read_vcf(text):
    samples = None
    rows = []
    for line in text.splitlines():
        if line.startswith('##'):
            continue
        fields = line.split('\t')
        if fields[0] == '#CHROM':
            samples = fields[9:]
            continue
        fmt = fields[8].split(':').index('GT')
        gts = [s.split(':')[fmt] for s in fields[9:]]
        info = dict(s.split('=', 1) for s in fields[7].split(';') if '=' in s)
        rows.append([*fields[:7], *gts, info.get('AC'), info.get('AN')])
    require(samples and rows, 'Empty control')
    return dict(samples=samples, rows=rows)


def original(exe):
    with tempfile.TemporaryDirectory(prefix='omics-merge-') as path:
        work = Path(path)
        def bcf(*args):
            return subprocess.check_output([str(exe), *map(str, args)], cwd=work, text=True)
        release = bcf('--version').splitlines()[:2]
        require(release == ['bcftools 1.9', 'Using htslib 1.9'], release)
        cohorts = []
        for name in inputs(work):
            bcf('view', '-Ob', '-o', name+'.bcf', name)
            bcf('index', name+'.bcf')
            cohorts.append(name+'.bcf')
        common = []
        for i in range(len(cohorts)):
            name = f'{i}.vcf.gz'
            bcf('isec', '-c', 'none', '-n=3', f'-w{i+1}', '-Oz', '-o', name, *cohorts)
            bcf('index', name)
            common.append(name)
        result = {'version': release, 'sha256': digest(exe)}
        for mode, files in [('union', cohorts), ('exact-shared', ['-m', 'none', *common])]:
            result[mode] = read_vcf(bcf('merge', '-Ov', *files))
        result['bytes'] = sum(f.stat().st_size for f in work.iterdir())
    require(not work.exists(), 'Private control directory still exists')
    result.update(cleanup=True, directory=work.name)
    return result


def summaries(work, expected, panel):
    import re
    sample_stats = [[0]*5 for name in expected['samples']]
    observed = [0]*9
    text = gzip.decompress((work / 'variants.vcf.gz').read_bytes()).decode()
    actual = read_vcf(text)
    require(actual['samples'] == expected['samples'], 'Cohort order or membership changed')
    require(len(actual['rows']) == len(expected['rows']), ('Site count', len(expected['rows']), len(actual['rows'])))
    body = [s for s in text.splitlines() if not s.startswith('#')]
    hits = misses = 0
    for got, want, line in zip(actual['rows'], expected['rows'], body):
        require(got[:-2] == want[:-2], ('Genotype or allele difference', got, want))
        row = line.split('\t')
        require(row[8] == 'GT', row[8])
        alleles = row[4].split(',')
        counts = [0]*(1+len(alleles))
        kinds = set()
        partial = missing = False
        for stat, gt in zip(sample_stats, want[7:-2]):
            tokens = re.split(r'[/|]', gt)
            called = [int(t) for t in tokens if t != '.']
            for a in called:
                counts[a] += 1
                if a:
                    kinds.add('snv' if len(row[3]) == len(alleles[a-1]) else 'indel')
            if not called:
                stat[4] += 1
                missing = True
            elif len(tokens) != len(called):
                stat[3] += 1
                partial = True
            elif len(tokens) == 1:
                stat[2] += 1
            else:
                stat[0] += 1
                stat[1] += len(set(called)) == 2
        observed[0] += 1
        observed[1] += bool(kinds)
        observed[2] += kinds == {'snv'}
        observed[3] += kinds == {'indel'}
        observed[4] += len(kinds) == 2
        observed[5] += not kinds and bool(sum(counts))
        observed[6] += not sum(counts)
        observed[7] += partial
        observed[8] += missing
        require(got[-2:] == [','.join(map(str, counts[1:])), str(sum(counts))], 'AC or AN')
        if panel is not None:
            ids = [panel.get((row[0], row[1], row[3], a), '.') for a in alleles]
            require('DBSNP='+','.join(ids) in row[7].split(';'), 'rsID mapping differs')
            misses += ids.count('.')
            hits += len(ids) - ids.count('.')
    samples = (work / 'heterozygosity.tsv').read_text().splitlines()[1:]
    require(len(samples) == len(sample_stats), 'Missing sample metrics')
    for row, name, (n, h, hap, partial, missing) in zip(samples, expected['samples'], sample_stats):
        fields = row.split('\t')
        require(fields[:3] == [name, str(n), str(h)], 'Heterozygote counts')
        require(list(map(int, fields[4:])) == [hap, partial, missing], 'Other genotype counts')
        require(float(fields[3]) == h/n if n else fields[3] == 'NA', 'Heterozygosity')
    counts = (work / 'variant-counts.tsv').read_text().splitlines()[1].split('\t')
    require(list(map(int, counts)) == observed, 'Site summary')
    require(int((work / 'variant-count.txt').read_text()) == observed[0], 'Count disagrees')
    return dict(sites=observed[0], observed_nonref=observed[1], samples=len(samples),
                calls=observed[0]*len(samples), rs_hits=hits, rs_unmatched=misses,
                projection_sha256=hashlib.sha256(text.encode()).hexdigest())


def public_panel(work, source):
    require(digest(source) == '3e4e339e0f683740649c0b29e35b8994a2e9ae16541ce9e9de909f18c53d54a6',
            'Check the public reference against REFERENCE-GCS.json')
    headers, rows, seen = [], [], set()
    with gzip.open(source, 'rt') as stream:
        for line in stream:
            fields = line.rstrip().split('\t')
            if line.startswith('##'):
                headers.append(line)
            elif line.startswith('#CHROM'):
                columns = fields
            elif len(fields[3]) == len(fields[4]) == 1 and fields[4] in 'ACGT' and fields[1] not in seen:
                seen.add(fields[1])
                rows.append(fields)
                if len(rows) == 400:
                    break
    require(len(rows) == 400 and len(columns) == 13, 'Expected 400 sites and four samples')
    for i in range(2):
        with (work / f'public{i}.vcf').open('w') as f:
            f.writelines(headers)
            f.write('\t'.join(columns[:9] + columns[9+2*i:11+2*i])+'\n')
            for j, r in enumerate(rows):
                if j % 3 != i:
                    f.write('\t'.join(r[:9] + r[9+2*i:11+2*i])+'\n')
    (work / 'public.txt').write_text('public0.vcf\npublic1.vcf\n')
    result = {}
    for mode in ('union', 'exact-shared'):
        expected = []
        for j, r in enumerate(rows):
            if mode == 'exact-shared' and j % 3 != 2:
                continue
            gt = [s.split(':')[0] if j % 3 != i//2 else './.' for i, s in enumerate(r[9:])]
            expected.append([*r[:7], *gt, None, None])
        result[mode] = dict(samples=columns[9:], rows=expected)
    return result


def compare(args, control, work):
    def cli(folder, build, method, *options):
        subprocess.run([args.java, '-jar', args.jar, 'bcftools-study', '--method', method, '--version',
                        '1.9', '--build', build, '--out', folder, '--no-config', '--no-log', *options],
                       cwd=work, check=True)
        return work / folder
    inputs(work)
    panel = {}
    for line in (work/'db.vcf').read_text().splitlines():
        if not line.startswith('#'):
            c, p, name, ref, alt, *_ = line.split('\t')
            panel[c, p, ref, alt] = name
    result = {}
    for mode in ('union', 'exact-shared'):
        dest = cli(mode, 'GRCh38', 'merge', '--engine', 'native', '--inputs', 'paths.txt',
                   '--sites', mode, '--dbsnp', 'db.vcf', '--dbsnp-release', '142')
        result[mode] = summaries(dest, control[mode], panel)
        replay = cli('summary-'+mode, 'GRCh38', 'summarize', '--input', dest/'variants.vcf.gz')
        result['single-'+mode] = summaries(replay, control[mode], None)
    for mode, expected in public_panel(work, args.panel).items():
        dest = cli('public-'+mode, 'GRCh37', 'merge', '--engine', 'native',
                   '--inputs', 'public.txt', '--sites', mode)
        result['public-'+mode] = summaries(dest, expected, None)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bcftools', type=Path)
    parser.add_argument('--control', required=True, type=Path)
    parser.add_argument('--jar', type=Path)
    parser.add_argument('--java', default='java')
    parser.add_argument('--panel', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.bcftools:
        with args.control.open('x') as f:
            json.dump(original(args.bcftools.resolve()), f)
    if args.jar:
        require(args.panel and args.out, 'Supply --panel and --out for a JAR check')
        args.jar = args.jar.resolve()
        args.panel = args.panel.resolve()
        control = json.loads(args.control.read_text())
        require(control['version'] == ['bcftools 1.9', 'Using htslib 1.9'], 'Reference release')
        with tempfile.TemporaryDirectory(prefix='native-merge-') as d:
            report = compare(args, control, Path(d))
        with args.out.open('x') as f:
            json.dump(report, f, indent=2)
    elif not args.bcftools:
        parser.error('Specify --jar or --bcftools')
