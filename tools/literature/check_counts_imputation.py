# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the packaged iDEP and Minimac commands on synthetic files only."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import tempfile
import zipfile


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--java', default='java')
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    with zipfile.ZipFile(jar) as z:
        import io
        data = z.read('org/jlinalg/idep/idep-session.zip')
        with zipfile.ZipFile(io.BytesIO(data)) as embedded:
            require(not embedded.testzip(), 'iDEP launcher damaged')
            for source in ['run.py', 'SessionCounts.R', 'legacy/Runtime.py', 'legacy/source-profile.json']:
                require(embedded.read(source), 'Empty helper ' + source)
        require(z.read('org/jlinalg/idep/export.R'), 'Missing exporter')

    checks = {}
    with tempfile.TemporaryDirectory() as folder:
        directory = Path(folder)

        def write(name, data):
            (directory / name).write_text(data, encoding='utf-8')

        def rows(name):
            with (directory / name).open(encoding='utf-8', newline='') as f:
                return list(csv.DictReader(f, delimiter='\t'))

        def run(output, *command, expected=0):
            result = subprocess.run([args.java, '-jar', str(jar), *command, '--out', output],
                                    cwd=directory, capture_output=True, timeout=90)
            require(result.returncode == expected, (output, result.returncode, result.stderr[-500:]))
            dest = directory / output
            status = json.loads((dest / 'analysis-status.json').read_text(encoding='utf-8'))
            require(status['exit_code'] == expected, status)
            if expected:
                tag = 'SKIP3' if expected == 3 else 'FAIL2'
                require(tag in (dest / 'WARNINGS.md').read_text(encoding='utf-8'), output)
                require(tag.encode() in result.stderr, output)
                require(not list(dest.glob('*.tsv')), output + ' left a partial result')
            checks[output] = status['status']

        counts = 'feature\tA\tB\tC\n' + ''.join(f'g{i}\t{i}\t{2*i}\t{4*i}\n' for i in range(1, 10))
        with gzip.open(directory / 'counts.tsv.gz', 'wt', encoding='utf-8') as f:
            f.write(counts + 'zero\t0\t0\t0\n')
        run('prep', 'idep', 'preprocess', '--counts', 'counts.tsv.gz')
        raw = rows('prep/raw-counts.tsv')
        require(len(raw) == 9 and all(int(r['B']) == 2 * int(r['A']) for r in raw), raw)
        factors = [float(r['size_factor']) for r in rows('prep/samples.tsv')]
        require(len(factors) == 3 and all(math.isclose(a, b, rel_tol=1e-13)
                                         for a, b in zip(factors, [0.5, 1, 2])), factors)
        values = rows('prep/transformed.tsv')
        require(len(values) == 9, 'Wrong count after filtering')
        for row in values:
            expected = math.log2(2 * int(row['feature'][1:]) + 4)
            require(all(abs(float(row[col]) - expected) < 1e-13 for col in 'ABC'), row)
        write('counts.tsv', counts)
        run('unavailable', 'idep', 'counts-original', '--counts', 'counts.tsv',
            '--runtime', 'absent-runtime', '--transport', 'absent-transport', expected=3)
        run('invalid-counts', 'idep', 'preprocess', '--counts', 'counts.tsv',
            '--min-cpm', '1000001', expected=2)

        header = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        entries = [('.01', '1'), ('.02', '.8'), ('.02', '.80000000000000001'), ('.25', '.9')]
        write('array.vcf', header + ''.join(
            f'chr1\t{i}\tx{i}\tA\tG\t.\tPASS\tAF={af};R2={r2}\n'
            for i, (af, r2) in enumerate(entries, 1)))
        write('sequence.vcf', header + ''.join(
            f'1\t{i}\ty{i}\tA\tG\t.\tPASS\tAC={ac};AN=100\n'
            for i, ac in enumerate([3, 4, 5, 1], 1)))
        for cohort, kept in [('bbj1', [1, 2, 3, 4]), ('ipsych-age', [2, 3, 4]), ('r022-array', [3, 4])]:
            run(cohort, 'minimac-tools', 'result-qc', '--input', 'array.vcf', '--cohort', cohort)
            records = (directory / cohort / 'retained.vcf').read_text(encoding='utf-8').splitlines()
            require([int(r.split('\t')[1]) for r in records if not r.startswith('#')] == kept, cohort)
        write('cohorts.tsv', 'cohort\trole\tbuild\tvcf\nchip\tarray\tGRCh38\tarray.vcf\n'
              'reference\twgs\tGRCh38\tsequence.vcf\n')
        command = ['minimac-tools', 'intersect-cohorts', '--cohorts', 'cohorts.tsv']
        run('joint', *command)
        require(rows('joint/retained.tsv') == [dict(chrom='1', pos='3', ref='A', alt='G')], 'Joint filter')
        write('sequence.vcf', header + '1\t3\ty3\tA\tG\t.\tPASS\tAC=1;AC=2;AN=100\n')
        run('duplicates', *command, expected=2)
        write('sequence.vcf', header + 'chr\t3\ty3\tA\tG\t.\tPASS\tAF=.25\n')
        run('no-contig', *command, expected=2)
    print(json.dumps(checks, sort_keys=True))


if __name__ == '__main__':
    main()
