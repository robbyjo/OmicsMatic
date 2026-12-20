# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify T1K calls against 1.0.5, the published P247 converter and archived evaluation table."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def sha(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def fixture(work, panel, dna):
    """Use two human genes per panel, six distinct allele groups each and synthetic pairs."""
    genes = ['HLA-A', 'HLA-B'] if panel == 'hla' else ['KIR2DL1', 'KIR2DL3']
    selected = {g: {} for g in genes}
    with dna.open(encoding='ascii') as stream:
        for head in stream:
            assert head.startswith('>')
            seq = next(stream).strip()
            gene, allele = head[1:].split()[0].split('*')
            if gene not in selected or set(seq) - set("ACGTN") or len(seq) < 1600:
                continue
            group = ':'.join(allele.split(':')[:2]) if panel == 'hla' else allele[:3]
            if len(selected[gene]) < 6:
                selected[gene].setdefault(group, (head, seq))
    ref = work / 'panel.fa'
    mates = [work / ('mate ' + str(i) + '.fq') for i in (1, 2)]
    n = 0
    with ref.open('x') as fasta, mates[0].open('x') as r1, mates[1].open('x') as r2:
        for gene in genes:
            assert len(selected[gene]) == 6, gene
            for index, (head, seq) in enumerate(selected[gene].values()):
                fasta.write(head + seq + '\n')
                if index >= 2:
                    continue
                for pos in range(0, len(seq) - 352, 19):
                    if "N" in seq[pos:pos + 352]:
                        continue
                    n += 1
                    forward = seq[pos:pos + 150]
                    reverse = seq[pos + 202:pos + 352].translate(str.maketrans('ACGT', 'TGCA'))[::-1]
                    for f, segment in [(r1, forward), (r2, reverse)]:
                        f.write('@read%d\n%s\n+\n%s\n' % (n, segment, 'I' * 150))
    return ref, mates, n


def direct(root, panel, runtime, ref, mates, converter, run):
    original = root / 'original'
    original.mkdir()
    sample = original / 'TEST'
    sample.mkdir()
    for dest, source in [('reference.fa', ref), ('r1.fq', mates[0]), ('r2.fq', mates[1])]:
        (sample / dest).symlink_to(source)
    extra = ['--alleleDigitUnits', '15', '--alleleDelimiter', ':'] if panel == 'hla' else []
    run(sample, '/usr/bin/perl', runtime / 'run-t1k', '-1', 'r1.fq', '-2', 'r2.fq',
        '-f', 'reference.fa', '-o', 't1k', '-t', '1', '--preset', panel + '-wgs', *extra)
    run(original, sys.executable, '-B', converter, '-t', './TEST', '-o', 'predictions.tsv')
    return sample, (original / 'predictions.tsv').read_bytes().split(b'\n', 1)[1]

EXPECTED = {
    "run-t1k": "43a021c0a5794fe088814edfb38010760d3137ce4fb05c7b2fac4e59d1fb7d68",
    "fastq-extractor": "3a2eea18919f7a10ed6b08875b4255a248a1c76137086d4534b0b7fec19e4054",
    "genotyper": "b37fc312cf19e7429d2aba13838af3b78af96423f8c0846a2b93527886523c57",
    "analyzer": "51ee8bfa1fff2a8e911f692e00a38eb57e7f33833fe430a71a414cd677c33ea3",
    "converter": "fa974c15e631fc8f164a61d3880ecc3ade5301278b49c7fa6349e8768ca21e3d",
    "common": "9bc52efeb3c3364dcbeed6da97cd142e3381ee20868d05d8f1fb2bc68e6995b1",
    "hla": "b2f0e6c1e5b6c906c2194cfbb978fa00634b738e9bac04b46401554f3c5fd20e",
    "kir": "a25a68b369aa4ea2557928060c2c73cf2ebae25120684093e6c3e44688549442",
    "evaluations": "6ae3ed87b810ffba7fcc2eeffb4f7d39a2e20f373e07f6ebe985a73b6154a6c2"
}


def verify(work, tools, log):
    env = dict(PATH='/usr/bin:/bin', OMP_NUM_THREADS='1', LC_ALL='C', PYTHONDONTWRITEBYTECODE='1',
               HOME=str(work), TMPDIR=str(work))
    if 'JAVA_TOOL_OPTIONS' in os.environ:
        env['JAVA_TOOL_OPTIONS'] = os.environ['JAVA_TOOL_OPTIONS']

    def run(folder, *args, code=0):
        print('Run', *args, file=log, flush=True)
        p = subprocess.run(args, cwd=folder, env=env, stdout=log, stderr=log,
                           stdin=subprocess.DEVNULL, timeout=180)
        if p.returncode != code:
            raise RuntimeError(f'{args[0]} exited {p.returncode}, expected {code}')

    def java(name, *args, code=0, status='completed'):
        out = work / name
        run(work, tools['java'], '-jar', tools['jar'], 't1k', *args, '--out', out,
            '--no-config', '--no-log', code=code)
        info = json.loads((out / 'analysis-status.json').read_bytes())
        assert info == dict(status=status, exit_code=code)
        assert (out / 'manifest.yaml').stat().st_size > 0
        warnings = (out / 'WARNINGS.md').read_text()
        if code:
            assert ('SKIP3' if code == 3 else 'FAIL2') in warnings
            assert not any((out / f).exists() for f in ['predictions.tsv', 'summary.tsv', 'calls.tsv',
                                                        't1k_genotype.tsv', 't1k_allele.tsv'])
        if status == 'no_result':
            assert 'NO_RESULT' in warnings
        return out

    for name in ('run-t1k', 'fastq-extractor', 'genotyper', 'analyzer'):
        assert tools[name].parent == tools['run-t1k'].parent
    runtime = tools['run-t1k'].parent
    cases = {}
    for panel in ('hla', 'kir'):
        root = work / panel
        root.mkdir()
        ref, mates, n = fixture(root, panel, tools[panel])
        source, pred = direct(root, panel, runtime, ref, mates, tools['converter'], run)
        assert n == (338 if panel == 'hla' else 266)
        args = ['run', '--panel', panel, '--reference', ref, '--sample', 'TEST',
                '--read1', mates[0], '--read2', mates[1]]
        output = java('run-' + panel, *args, '--runtime', runtime)
        gt, al = 't1k_genotype.tsv', 't1k_allele.tsv'
        assert all(sha(source / f) == sha(output / f) for f in (gt, al))
        converted = java('convert-' + panel, 'convert', '--genotype', source / gt, '--allele', source / al,
                         '--sample', 'TEST')
        assert pred == (output / 'predictions.tsv').read_bytes() == (converted / 'predictions.tsv').read_bytes()
        assert len(pred.splitlines()) == 3 and sha(output / 'calls.tsv') == sha(converted / 'calls.tsv')
        assert set(p.name for p in output.iterdir()) == {gt, al, 'calls.tsv', 'predictions.tsv',
                'manifest.yaml', 't1k.log', 'WARNINGS.md', 'analysis-status.json'}
        if panel == 'kir':
            assert b'|' in pred and b'<MISSING>' in pred
            assert 'AMBIGUITY' in (output / 'WARNINGS.md').read_text()
        cases[panel] = dict(read_pairs=n, alleles=12, genes=2, raw_tables_match=True, converter_match=True,
                            index_sha256=sha(ref), genotype_sha256=sha(output / gt),
                            allele_sha256=sha(output / al), predictions_sha256=sha(output / 'predictions.tsv'),
                            calls_sha256=sha(output / 'calls.tsv'))

    java('missing', *args, '--runtime', work / 'absent', code=3, status='skipped')
    wrong = root / 'broken'
    wrong.mkdir()
    (wrong / 'run-t1k').write_text('invalid')
    (wrong / 'run-t1k').chmod(0o700)
    for name in ('fastq-extractor', 'analyzer', 'genotyper'):
        (wrong / name).write_bytes(tools[name].read_bytes())
        (wrong / name).chmod(0o700)
    java('wrong', *args, '--runtime', wrong, code=2, status='failed')
    copy = sha(output / gt)
    run(work, tools['java'], '-jar', tools['jar'], 't1k', *args, '--runtime', runtime,
        '--out', output, '--no-config', '--no-log', code=2)
    assert copy == sha(output / gt)
    mates[1].write_text('@mismatched\nA\n+\nI\n')
    java('bad', *args, '--runtime', runtime, code=2, status='failed')
    for mate in mates:
        mate.write_bytes(b'')
    java('empty', *args, '--runtime', runtime, status='no_result')
    cases.update(missing='skipped', wrong_version='failed', mismatched='failed',
                 existing='preserved', empty='no_result')

    dest = java('benchmark', 'evaluate', '--table', tools['evaluations'])
    lines = (dest / 'summary.tsv').read_text().splitlines()
    assert lines[1:] == ['MHC\t3204\t2053\t2296\t208\t48\t554\t98\t0\t2504\t2650',
                         'KIR\t1369\t792\t482\t436\t182\t111\t158\t0\t918\t1258'], lines
    manifest = (dest / 'manifest.yaml').read_text()
    for item in ('rows: 14177', 'retained_rows: 4573', 'samples: 40', 'genes: 57',
                 'complete_gene_sample_grid: true'):
        assert item in manifest.splitlines(), item
    cases['archived'] = dict(rows=14177, samples=40, genes=57, retained_rows=4573,
                             summary=lines, sha256=sha(dest / 'summary.tsv'))
    return cases


def main():
    if not __debug__:
        raise SystemExit('Run without Python optimization to enable checks.')
    a = argparse.ArgumentParser(description=__doc__)
    for option in ('runtime', 'jar', 'hla', 'kir', 'converter', 'evaluations', 'out'):
        a.add_argument('--' + option, type=Path, required=True)
    a.add_argument('--java', type=Path, default=Path('/usr/bin/java'))
    args = a.parse_args()
    if args.out.exists():
        a.error('Specify a new output file.')
    paths = {k: v.resolve(strict=True) for k, v in vars(args).items() if k not in ('runtime', 'out')}
    paths.update(verifier=Path(__file__).resolve(strict=True), common=paths['converter'].with_name('common.py'))
    for name in ('run-t1k', 'fastq-extractor', 'genotyper', 'analyzer'):
        paths[name] = (args.runtime / name).resolve(strict=True)
    hashes = {k: sha(p) for k, p in paths.items()}
    for key, digest in EXPECTED.items():
        if hashes[key] != digest:
            a.error('Incorrect version or file digest for ' + key)
    with tempfile.NamedTemporaryFile(mode='w', delete=False, prefix='t1k-control-', suffix='.log') as log:
        try:
            with tempfile.TemporaryDirectory(prefix='t1k-verify-') as temp:
                cases = verify(Path(temp), paths, log)
            assert hashes == {k: sha(p) for k, p in paths.items()}
        except Exception:
            print('Private diagnostic log', log.name, file=sys.stderr)
            raise
    Path(log.name).unlink()
    with args.out.open('x', encoding='utf8') as f:
        json.dump(dict(status='verified', inputs=hashes, cases=cases), f, indent=2, sort_keys=True)
        f.write('\n')


if __name__ == '__main__':
    main()
