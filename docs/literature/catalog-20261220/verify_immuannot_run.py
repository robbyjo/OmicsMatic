# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a Java Immuannot run on the original assembly with a direct upstream run."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from direct_immuannot import gtf_hash, sha, INVENTORY


def compare(folder, paths, log):
    original = json.loads(paths['report'].read_bytes())
    assert original['assembly'] == sha(paths['assembly'])
    assert original['direct_script'] == sha(paths['direct'])
    assert original['inventory'] == sha(paths['manifest']) == INVENTORY
    assert original['sha256'] == sha(paths['reference'])
    assert original['stable_gtf_sha256'] == gtf_hash(paths['reference'])
    runtime = paths['manifest'].parent
    env = dict(LC_ALL='C', PATH='/usr/bin:/bin', HOME=str(folder), TMPDIR=str(folder),
               OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    if 'JAVA_TOOL_OPTIONS' in os.environ:
        env['JAVA_TOOL_OPTIONS'] = os.environ['JAVA_TOOL_OPTIONS']

    def java(name, location, assembly, code=0, status='completed', timeout=2400):
        out = folder / name
        command = [paths['java'], '-jar', paths['jar'], 'immuannot', 'run', '--runtime', location,
                   '--assembly', assembly, '--sample', 'CONTROL', '--out', out, '--timeout', str(timeout),
                   '--no-log', '--no-config']
        # Timeout control belongs to the adapter, which owns the full process tree.
        p = subprocess.run(command, cwd=folder, stdin=subprocess.DEVNULL, stderr=log, stdout=log, env=env)
        if p.returncode != code:
            if (out / 'hap1.log').exists():
                log.write((out / 'hap1.log').read_text(errors='replace')[-2000:])
            raise RuntimeError(f'Unexpected exit code {p.returncode} for {name}')
        assert json.loads((out / 'analysis-status.json').read_bytes()) == dict(status=status, exit_code=code)
        if code:
            assert ('SKIP3' if code == 3 else 'FAIL2') in (out / 'WARNINGS.md').read_text()
            assert not (out / 'baseline.tsv').exists() and not (out / 'hap1.gtf.gz').exists()
        return out

    java('missing', folder / 'absent', paths['assembly'], 3, 'skipped')
    other = folder / 'wrong'
    other.mkdir()
    (other / 'SHA256SUMS').write_text('not this release\n')
    java('bad', other, paths['assembly'], 2, 'failed')
    invalid = folder / 'incomplete.fa'
    invalid.write_text('>missing\n')
    java('invalid', runtime, invalid, 2, 'failed')
    expired = java('timeout', runtime, paths['assembly'], 2, 'failed', 1)
    assert 'exceeded --timeout' in (expired / 'WARNINGS.md').read_text()
    result = java('full example', runtime, paths['assembly'])
    gtf = result / 'hap1.gtf.gz'
    assert set(x.name for x in result.iterdir()) == {
        'analysis-status.json', 'WARNINGS.md', 'manifest.yaml', 'hap1.log', 'hap1.gtf.gz', 'baseline.tsv'}
    assert 'REFERENCE ADJUSTMENT' in (result / 'WARNINGS.md').read_text()
    manifest = (result / 'manifest.yaml').read_text()
    assert original['original_table'] in manifest and original['temporary_table'] in manifest
    assert gtf_hash(gtf) == original['stable_gtf_sha256']
    body = gzip.decompress(gtf.read_bytes())
    assert body.count(b'\tgene\t') == original['genes']
    assert body.count(b'\ttranscript\t') == original['transcripts']
    (folder / 'CONTROL.1.gtf.gz').symlink_to(paths['reference'])
    subprocess.run([sys.executable, '-B', paths['converter'], '-a', 'CONTROL.1.gtf.gz', '-o', 'expected.tsv'],
                   check=True, cwd=folder, stdin=subprocess.DEVNULL, stdout=log, stderr=log, env=env, timeout=180)
    baseline = result / 'baseline.tsv'
    assert baseline.read_bytes() == (folder / 'expected.tsv').read_bytes()
    return dict(stable_gtf_sha256=gtf_hash(gtf), baseline_sha256=sha(baseline),
                genes=original['genes'], transcripts=original['transcripts'],
                baseline_rows=len(baseline.read_text().splitlines())-1,
                reference_adjustment=True, direct_match=True, converter_match=True,
                missing='skipped', changed_inventory='failed', malformed='failed', timeout='failed')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('runtime', 'jar', 'converter', 'control', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--java', type=Path, default=Path('/usr/bin/java'))
    a = parser.parse_args()
    if a.out.exists():
        parser.error('Choose a new report path.')
    paths = dict(java=a.java.resolve(strict=True), jar=a.jar.resolve(strict=True),
                 manifest=(a.runtime / 'SHA256SUMS').resolve(strict=True),
                 assembly=a.runtime / 'example/test.fa.gz', report=a.control / 'comparison.json',
                 reference=a.control / 'original.gtf.gz', converter=a.converter.resolve(strict=True),
                 common=a.converter.resolve().with_name('common.py'), verifier=Path(__file__),
                 direct=Path(__file__).with_name('direct_immuannot.py'))
    paths = {k: v.resolve(strict=True) for k, v in paths.items()}
    before = {k: sha(v) for k, v in paths.items()}
    if before['converter'] != 'd0de6e4bec652e7c239ce6255a117804f01ceea127f87222059a09076685032d' or \
            before['common'] != '9bc52efeb3c3364dcbeed6da97cd142e3381ee20868d05d8f1fb2bc68e6995b1':
        parser.error('Check the author scripts at locityper-bench ed5c5b4.')
    with tempfile.NamedTemporaryFile(mode='w', delete=False, prefix='im-compare-', suffix='.log') as log:
        try:
            with tempfile.TemporaryDirectory(prefix='im-compare-') as tmp:
                report = compare(Path(tmp), paths, log)
            assert before == {k: sha(v) for k, v in paths.items()}
        except BaseException:
            print('Private diagnostic log', log.name, file=sys.stderr)
            raise
    Path(log.name).unlink()
    with a.out.open('x', encoding='utf8') as f:
        json.dump(dict(status='verified', inputs=before, cases=report), f, indent=2, sort_keys=True)
        f.write('\n')
