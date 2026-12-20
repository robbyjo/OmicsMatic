# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Java conversion and copy matching against unmodified P247 scripts and public tables."""
import argparse
import csv
from collections import defaultdict
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile


EXPECTED = {
    "converter": "d0de6e4bec652e7c239ce6255a117804f01ceea127f87222059a09076685032d",
    "accuracy": "b9700aa5158d628e9555be5075b0ad5a646742aa3c7e3bd51fa0dfb4a0bb85de",
    "common": "9bc52efeb3c3364dcbeed6da97cd142e3381ee20868d05d8f1fb2bc68e6995b1",
    "hprc": "902fc54a392d049f3d3119333d2cdbd355e60a165eb58ee8dbb82a26fa4b59bc",
    "truth": "694353f688126ee469f05c3545d1159aa31cd2b5085e06117e377c63032f0264",
    "evaluations": "6ae3ed87b810ffba7fcc2eeffb4f7d39a2e20f373e07f6ebe985a73b6154a6c2"
}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check(root, paths, log):
    def run(*args, code=0):
        done = subprocess.run(args, cwd=root, stdin=subprocess.DEVNULL, stdout=log, stderr=log, timeout=300)
        if done.returncode != code:
            raise ValueError(f'{args[0]} returned {done.returncode}, expected {code}. Inspect the log.')

    def java(directory, *args, code=0, status='completed'):
        dest = root / directory
        run(paths['java'], '-jar', paths['jar'], 'immuannot', *args,
            '--out', dest, '--no-config', '--no-log', code=code)
        assert json.loads((dest / 'analysis-status.json').read_bytes()) == dict(status=status, exit_code=code)
        if code:
            assert ('SKIP3' if code == 3 else 'FAIL2') in (dest / 'WARNINGS.md').read_text()
            assert not any((dest / x).exists() for x in ('scores.tsv', 'baseline.tsv', 'summary.tsv'))
        return dest

    def convert(name, files):
        manifest = root / (name + '.tsv')
        original = root / (name + '.baseline')
        with manifest.open('x', encoding='ascii') as f:
            f.write('sample\thap1\thap2\n')
            for sample, pair in sorted(files.items()):
                assert 1 in pair
                f.write(f'{sample}\t{pair[1]}\t{pair.get(2, ".")}\n')
        ordered = [p for pair in files.values() for p in pair.values()]
        run(sys.executable, '-B', paths['converter'], '-a', *ordered, '-o', original)
        result = java(name, 'convert', '--samples', manifest) / 'baseline.tsv'
        assert result.read_text() == original.read_text(), name
        return result

    def indexed(table):
        with table.open(encoding='utf8') as stream:
            return {(r['sample'], r['gene']): (r['alleles1'], r['alleles2'])
                    for r in csv.DictReader(stream, delimiter='\t')}

    legacy = defaultdict(dict)
    (root / 'legacy').mkdir()
    with tarfile.open(paths['hprc']) as archive:
        for member in archive:
            if not member.isfile() or not member.name.endswith('.gtf.gz'):
                continue
            name = Path(member.name).name
            if name.startswith('._') or name == 'bk.HG03516.2.gtf.gz':
                continue
            match = re.fullmatch(r'([A-Za-z0-9_-]+)\.([012])\.gtf\.gz', name)
            assert match and member.size < 1000000
            sample, phase = match.groups()
            dest = Path('legacy') / name
            (root / dest).write_bytes(archive.extractfile(member).read())
            idx = max(1, int(phase))
            assert idx not in legacy[sample]
            legacy[sample][idx] = dest
    assert sum(map(len, legacy.values())) == 95 and len(legacy) == 48
    older = convert('old', legacy)

    # Reconstruct converter inputs solely for a lossless format test, never as original GTFs.
    truth = root / 'truth.tsv'
    truth.write_bytes(gzip.decompress(paths['truth'].read_bytes()))
    published = indexed(truth)
    assert len(published) == 3038
    prior = indexed(older)
    shared = set(prior) & set(published)
    different = sum(prior[k] != published[k] for k in shared)
    assert len(shared) == 2976 and different > 0
    records = defaultdict(list)
    for (sample, gene), pair in published.items():
        assert re.fullmatch('[A-Za-z0-9_-]+', sample)
        for phase, cell in enumerate(pair, 1):
            if cell == '<HAPLOID>':
                continue
            buf = records[sample, phase]
            if cell == '<MISSING>':
                buf.append('## gene (copy num = 0): ' + gene)
            else:
                for call in cell.split(';'):
                    options = ','.join(gene + '*' + alt for alt in call.split('|'))
                    buf.append('demo\tIPD\ttranscript\t1\t1\t.\t+\t.\t'
                               f'gene_name "{gene}"; consensus "test"; alleles "{options}";')
    (root / 'mock').mkdir()
    mock = defaultdict(dict)
    for (sample, phase), lines in records.items():
        p = Path('mock') / (sample + '.' + str(phase) + '.gtf')
        (root / p).write_text('\n'.join(lines) + '\n', encoding='ascii')
        mock[sample][phase] = p
    restored = convert('roundtrip', mock)
    assert truth.read_bytes() == restored.read_bytes()

    # Only the first two paired fields come from T1K. Further rows pad extra baseline copies.
    grouped = defaultdict(list)
    with gzip.open(paths['evaluations'], 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            grouped[row['gene'], row['sample']].append((row['pred'], row['qual']))
    pred = root / 'predictions.tsv'
    with pred.open('x', encoding='ascii') as f:
        f.write('gene\tsample\talleles\n')
        for (gene, sample), values in grouped.items():
            if values[0][0] == '<INPUT_MISSING>':
                assert all(a == '<INPUT_MISSING>' for a, q in values)
                continue
            assert len(values) >= 2 and all(a == '<MISSING>' for a, q in values[2:])
            f.write('\t'.join([gene, sample] + [a + ' ' + q for a, q in values[:2]]) + '\n')
    reference = root / 'accuracy.tsv'
    run(sys.executable, '-B', paths['accuracy'], '-b', truth, '-p', pred, '-o', reference)
    score = java('scored', 'compare', '--baseline', truth, '--predictions', pred)
    lines = (score / 'scores.tsv').read_text().splitlines()
    assert lines == reference.read_text().splitlines() and len(lines) == 14178
    summary = (score / 'summary.tsv').read_text().splitlines()
    assert [s.split('\t')[:3] for s in summary[1:]] == [['MHC', '3204', '2053'], ['KIR', '1369', '792']]
    old_scores = gzip.decompress(paths['evaluations'].read_bytes()).decode().splitlines()
    assert len(old_scores) == len(lines)
    changed = sum(a != b for a, b in zip(lines, old_scores))
    assert changed == 0, 'Score replay differs from the published evaluation'
    assert len(shared) == 2976 and different == 499, 'Unexpected cross-release comparison'
    java('missing', 'run', '--runtime', root / 'absent', code=3, status='skipped')
    bad = root / 'broken.tsv'
    bad.write_text('sample\thap1\thap2\nX\tno.gtf\t.\n')
    java('skip', 'convert', '--samples', bad, code=3, status='skipped')
    java('bad', 'compare', '--baseline', bad, '--predictions', pred, code=2, status='failed')
    return dict(legacy_files=95, excluded_backup='bk.HG03516.2.gtf.gz', legacy_samples=len(legacy),
                legacy_rows=len(prior), legacy_python_match=True, legacy_sha256=sha(older), overlap=len(shared),
                differences_against_newer_release=different, reconstructed_baseline_match=True,
                published_rows=len(published), published_samples=len(mock), baseline_sha256=sha(restored),
                replay_rows=len(lines)-1, matches_author_scorer=True, differences_against_archived_scores=changed,
                score_sha256=sha(score / 'scores.tsv'), summary=summary, missing='skipped',
                missing_gtf='skipped', malformed='failed')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    for item in ('jar', 'java', 'converter', 'accuracy', 'hprc', 'truth', 'evaluations', 'out'):
        parser.add_argument('--' + item, type=Path, required=True)
    args = parser.parse_args()
    paths = {k: v.resolve(strict=True) for k, v in vars(args).items() if k != 'out'}
    if args.out.exists() or paths['converter'].parent != paths['accuracy'].parent:
        parser.error('Use a new output and keep the three author scripts together.')
    paths['common'] = paths['converter'].with_name('common.py')
    paths['verifier'] = Path(__file__).resolve()
    before = {k: sha(v) for k, v in paths.items()}
    for key, digest in EXPECTED.items():
        if digest != before[key]:
            parser.error('Unexpected control digest for ' + key)
    with tempfile.NamedTemporaryFile(mode='w', delete=False, prefix='im-check-', suffix='.log') as log:
        try:
            with tempfile.TemporaryDirectory(prefix='im-check-') as folder:
                result = check(Path(folder), paths, log)
            assert before == {k: sha(v) for k, v in paths.items()}
        except BaseException:
            print('Check diagnostics at', log.name, file=sys.stderr)
            raise
    Path(log.name).unlink()
    with args.out.open('x', encoding='utf8') as f:
        json.dump(dict(status='verified', inputs=before, cases=result), f, indent=2, sort_keys=True)
        f.write('\n')
