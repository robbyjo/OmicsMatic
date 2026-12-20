# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the P247 seed schedule and paired ART runs on the two HG00438 excerpts.

Run with Python 3.11+ on the same host as the pinned ART installation and Java.
Only the report is retained. The 12 kb excerpts are controls, not full haplotypes.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


SAMPLE = 'HG00438'
EXECUTABLE = 'art_illumina.exe' if os.name == 'nt' else 'art_illumina'
PINNED = {
    'seeds': 'b66570577c579dc354b6dd4014d66a3f4f0a2e74839a5a0af548d8bac1302c91',
    'hap1': '31ba749d838ec61369bbede3d98715a769504c01b149df5343482999b5353aef',
    'hap2': '12dd197a3f36ae86a34a595dadc168844f0e6e5ea6f9c2fa2175647e60dd52e9',
    'executable': ('f93b8adfa8769e25d1de6f8947548300d86c5cb2fb7ae9b059d8dedef656c7b6' if os.name == 'nt' else
                   '279c6dfbde61500df632cd7970b3bd6ea6b02b69d35d15970019ab09eb55d6df'),
}
LICENSE = '8ceb4b9ee5adedde47b31e975c1d90c73ad27b6b165a1dcd80c7c545eb65b903'
PLAN = 'sample\thaplotype\treplicate\thex\tseed'
STATS = 'pairs\tbases\tq30\tambiguous'


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def schedule(seeds):
    payload = gzip.decompress(seeds.read_bytes())
    assert hashlib.sha256(payload).hexdigest() == 'f8306e7e46922352f752e79f4b5d25b2b4d54ba489c684c4e5dfcd9348e06248'
    header, *lines = payload.decode('ascii').splitlines()
    assert header == 'haplotype\tseed' and len(lines) == 1320
    counts = Counter()
    rows = []
    for line in lines:
        tag, encoded = line.split('\t')
        sample, hap = tag.split('.')
        counts[tag] += 1
        rows.append((sample, int(hap), counts[tag], encoded, int(encoded, 16)))
    assert len(counts) == 88 and set(counts.values()) == {15}
    assert len({r[0] for r in rows}) == 44 and len({r[4] for r in rows}) == 1319
    assert [r[:3] for r in rows if r[3] == '20F71720'] == [('HG02109', 1, 8), ('HG02109', 2, 7)]
    return rows


def table(path, header, rows):
    expected = header + '\n' + ''.join('\t'.join(map(str, row)) + '\n' for row in rows)
    assert path.read_bytes() == expected.encode('ascii'), f'Unexpected rows in {path.name}'


def check_log(log, seed):
    lines = {line.strip() for line in log.splitlines()}
    assert b'Q Version 2.5.8 (June 7, 2016)' in log
    assert b'Paired-end sequencing simulation' in lines
    assert f'The random seed for the run: {seed}'.encode('ascii') in lines


def counts(first, second, contig):
    """Check every record of one direct run, without pooling repeated names."""
    mates = []
    q30 = ambiguous = bases = 0
    for index, data in enumerate((first, second), 1):
        lines = data.replace(b'\r\n', b'\n').split(b'\n')
        assert len(lines) == 4 * 40 + 1 and lines[-1] == b''
        names = []
        for pos in range(0, 160, 4):
            name, seq, plus, qual = lines[pos:pos + 4]
            assert name.startswith(b'@' + contig + b'-') and name.endswith(b'/' + str(index).encode('ascii'))
            names.append(name[:-2])
            assert len(seq) == len(qual) == 150 and plus == b'+'
            assert set(seq) <= set(b'ACGTN') and 33 <= min(qual) <= max(qual) <= 126
            bases += len(seq)
            ambiguous += seq.count(b'N')
            q30 += sum(q >= 63 for q in qual)
        mates.append(names)
    assert mates[0] == mates[1]
    return len(mates[0]), bases, q30, ambiguous


def verify(folder, paths, runtime):
    env = dict(os.environ, LC_ALL='C', OMP_NUM_THREADS='1', TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder))
    env.pop('GSL_RNG_SEED', None)
    env.pop('GSL_RNG_TYPE', None)

    def java(name, mode, *args, code=0, status='completed'):
        out = folder / name
        cmd = [paths['java'], '-jar', paths['jar'], 'art-illumina', mode, *args,
               '--out', out, '--no-config', '--no-log']
        # The Java adapter owns timeouts for its subprocesses.
        result = subprocess.run(cmd, env=env, cwd=folder, capture_output=True, stdin=subprocess.DEVNULL)
        assert result.returncode == code, (name, result.returncode, result.stderr[-1000:])
        if name == 'existing':
            assert b'FAIL2' in result.stderr
            return out
        assert json.loads((out / 'analysis-status.json').read_bytes()) == dict(status=status, exit_code=code)
        warnings = (out / 'WARNINGS.md').read_text(encoding='utf8')
        assert (out / 'manifest.yaml').is_file()
        if code:
            assert ('SKIP3' if code == 3 else 'FAIL2') in warnings
            assert not any((out / f).exists() for f in ('reads', 'plan.tsv', 'runs.tsv', 'check.tsv'))
        return out

    rows = schedule(paths['seeds'])
    plan = java('full plan', 'plan', '--seeds', paths['seeds'])
    table(plan / 'plan.tsv', PLAN, rows)
    warning = (plan / 'WARNINGS.md').read_text(encoding='utf8')
    assert 'REPEATED SEED' in warning and 'HG02109' in warning and '20F71720' in warning
    selected = [r for r in rows if r[0] == SAMPLE]
    assert len(selected) == 30

    def run(name, location, code=0, status='completed', swapped=False):
        a, b = (2, 1) if swapped else (1, 2)
        return java(name, 'run', '--seeds', paths['seeds'], '--runtime', location, '--sample', SAMPLE,
                    '--hap1', paths[f'hap{a}'], '--hap2', paths[f'hap{b}'], code=code, status=status)

    java_existing = folder / 'existing'
    java_existing.mkdir()
    marker = java_existing / 'keep.txt'
    marker.write_bytes(b'unchanged')
    run('existing', runtime, 2)
    assert list(java_existing.iterdir()) == [marker] and marker.read_bytes() == b'unchanged'
    run('missing', folder / 'absent', 3, 'skipped')
    bad = folder / 'changed'
    bad.mkdir()
    (bad / 'GPLv3.txt').write_bytes((runtime / 'GPLv3.txt').read_bytes())
    (bad / EXECUTABLE).write_bytes(b'incorrect digest\n')
    (bad / EXECUTABLE).chmod(0o700)
    wrong = run('wrong', bad, 2, 'failed')
    assert 'digest' in (wrong / 'WARNINGS.md').read_text(encoding='utf8')
    swapped = run('swapped', runtime, 2, 'failed', True)
    assert 'phase tag' in (swapped / 'WARNINGS.md').read_text(encoding='utf8')

    result = run('simulation', runtime)
    assert 'PLATFORM DIFFERENCES' in (result / 'WARNINGS.md').read_text(encoding='utf8')
    table(result / 'plan.tsv', PLAN, selected)
    direct = folder / 'direct'
    direct.mkdir()
    contigs = {}
    for hap in (1, 2):
        data = paths[f'hap{hap}'].read_bytes()
        assert hashlib.sha256(data).hexdigest() == PINNED[f'hap{hap}']
        title, *lines = data.splitlines()
        assert title.startswith(f'>{SAMPLE}#{hap}#'.encode('ascii')) and len(b''.join(lines)) == 12000
        contigs[hap] = title[1:]
        (direct / f'hap{hap}.fa').write_bytes(data)

    hashes = {}
    observed = []
    for row in selected:
        _, hap, replicate, _, seed = row
        prefix = f'h{hap}_r{replicate:02d}_'
        cmd = [paths['executable'], '-q', '-ss', 'HS25', '-m', '500', '-s', '20', '-l', '150', '-f', '1',
               '-na', '-rs', str(seed), '-i', f'hap{hap}.fa', '-o', prefix]
        upstream = subprocess.run(cmd, cwd=direct, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  stdin=subprocess.DEVNULL, timeout=120, check=True)
        check_log(upstream.stdout, seed)
        check_log((result / 'logs' / (prefix + 'art.log')).read_bytes(), seed)
        files = []
        raw = []
        for i in (1, 2):
            name = f'{prefix}{i}.fq'
            key = 'reads/' + name
            reference = (direct / name).read_bytes()
            assert (result / key).read_bytes() == reference, f'ART mate differs for {key}'
            hashes[key] = hashlib.sha256(reference).hexdigest()
            files.append(key)
            raw.append(reference)
        observed.append((*row, *files, *counts(*raw, contigs[hap])))

    assert len(hashes) == 60
    assert {p.relative_to(result).as_posix() for p in (result / 'reads').iterdir()} == set(hashes)
    table(result / 'runs.tsv', PLAN + '\tfirst\tsecond\t' + STATS, observed)
    first = observed[0]
    checked = java('checked', 'check', '--first', result / first[5], '--second', result / first[6])
    table(checked / 'check.tsv', STATS, [first[-4:]])
    pairs, bases, q30, ambiguous = (sum(row[k] for row in observed) for k in range(7, 11))
    assert pairs == 1200 and bases == 360000 and all(r[7] == 40 for r in observed)
    return dict(plan_rows=len(rows), samples=len({r[0] for r in rows}), unique_seeds=len({r[4] for r in rows}),
                repeated_seed_preserved=True, runs=len(observed), fastq_files=len(hashes), pairs_per_run=40,
                pairs=pairs, bases=bases, q30=q30, ambiguous=ambiguous, direct_match=True,
                stats_match=True, check_match=True, missing='skipped', changed_runtime='failed',
                swapped='failed', existing='preserved', plan_sha256=sha(plan / 'plan.tsv'),
                runs_sha256=sha(result / 'runs.tsv'), fastq_sha256=hashes)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('java', 'jar', 'runtime', 'seeds', 'hap1', 'hap2', 'out'):
        parser.add_argument('--' + key, type=Path, required=True)
    a = parser.parse_args()
    if not a.java.is_absolute() or a.out.exists() or a.out.is_symlink():
        parser.error('Use an absolute Java executable and a new report path.')
    if sys.platform not in ('win32', 'linux'):
        parser.error('Use the pinned Windows or Linux x86-64 runtime.')
    runtime = a.runtime.resolve(strict=True)
    paths = {k: getattr(a, k).resolve(strict=True) for k in ('java', 'jar', 'seeds', 'hap1', 'hap2')}
    paths.update(executable=runtime / EXECUTABLE, verifier=Path(__file__).resolve(strict=True))
    before = {k: sha(p) for k, p in paths.items()}
    for name, expected in PINNED.items():
        if before[name] != expected:
            parser.error(f'Wrong {name} digest. Restore the pinned P247 control files and ART release.')
    license_path = runtime / 'GPLv3.txt'
    if sha(license_path) != LICENSE:
        parser.error('Restore GPLv3.txt from the original pinned installation.')
    with tempfile.TemporaryDirectory(prefix='art-p247-') as tmp:
        report = verify(Path(tmp).resolve(strict=True), paths, runtime)
    assert before == {k: sha(p) for k, p in paths.items()} and sha(license_path) == LICENSE
    with a.out.open('x', encoding='utf8', newline='\n') as handle:
        json.dump(dict(status='verified', inputs=before, cases=report), handle, indent=2, sort_keys=True)
        handle.write('\n')
