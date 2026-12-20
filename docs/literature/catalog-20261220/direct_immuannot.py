# SPDX-License-Identifier: GPL-3.0-or-later
"""One direct, single-threaded comparison with the original e8da19c executable."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import tempfile


INVENTORY = 'ce4fe46775fe6b8bcbbd38a8da6daab9180439ec4bfffc1d72cd277e187a922c'


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def gtf_hash(path):
    with gzip.open(path, 'rb') as stream:
        return hashlib.sha256(b''.join(line for line in stream if not line.startswith(b'## date: '))).hexdigest()


def run(folder, args, log, env, timeout=2400):
    with subprocess.Popen(args, cwd=folder, env=env, stdin=subprocess.DEVNULL, stdout=log,
                          stderr=subprocess.STDOUT, start_new_session=True) as process:
        try:
            code = process.wait(timeout)
        except BaseException:
            if process.poll() is None:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
            raise
    if code:
        raise RuntimeError(f'{args[0]} failed with code {code}')


def direct(runtime, result):
    manifest = runtime / 'SHA256SUMS'
    if sha(manifest) != INVENTORY:
        raise ValueError('Check the reference release and pinned runtime.')
    for line in manifest.read_text().splitlines():
        key, member = line.split('  ', 1)
        if sha(runtime / member) != key:
            raise ValueError(f'Unexpected component {member}')
    if result.exists():
        raise ValueError('Choose a new direct-control directory.')
    result.mkdir(mode=0o700)
    with tempfile.TemporaryDirectory(prefix='im-direct-') as tmp, (result / 'reference.log').open('xb') as log:
        folder = Path(tmp)
        (folder / 'app').symlink_to(runtime)
        (folder / 'assembly.fa.gz').symlink_to(runtime / 'example/test.fa.gz')
        # The final supplemental DRB3 record in this exact archive has two joined fields.
        reference = folder / 'reference'
        reference.mkdir()
        for path in (runtime / 'reference').iterdir():
            if path.name != 'alleles.csv.gz':
                (reference / path.name).symlink_to(path)
        index = 'alleles.csv.gz'
        data = gzip.decompress((runtime / 'reference' / index).read_bytes())
        original_hash = hashlib.sha256(data).hexdigest()
        if original_hash != '8890cf2eba1eebee2c05288dac931fd28c42d3850ecb05a4007d66620ff302ea':
            raise ValueError('Unexpected uncompressed allele table')
        repaired = data.replace(b' type=gene\t', b'\ttype=gene\t').replace(
            b' stopCodon=TGA:6974..6976', b'\tstopCodon=TGA:6974..6976')
        corrected_hash = hashlib.sha256(repaired).hexdigest()
        if corrected_hash != '869ca84723477ce6ef9b9d8f11b029557aa09043070114213683bcd82691f46c':
            raise ValueError('Unexpected temporary allele table')
        (reference / index).write_bytes(gzip.compress(repaired, mtime=0))
        env = dict(LC_ALL='C', PATH='./app/bin:/usr/bin:/bin', SHELLOPTS='errexit:pipefail',
                   OMP_NUM_THREADS='1', PYTHONHASHSEED='0', PYTHONDONTWRITEBYTECODE='1', HOME=tmp, TMPDIR=tmp)
        args = ['/bin/bash', 'app/scripts/immuannot.sh', '-c', 'assembly.fa.gz',
                '-r', 'reference', '-o', 'original', '-t', '1']
        run(folder, args, log, env)
        target = result / 'original.gtf.gz'
        shutil.copyfile(folder / target.name, target)
        body = gzip.decompress(target.read_bytes())
        if not body.startswith(b'## format: gtf\n') or b'\ttranscript\t' not in body or b'consensus "' not in body:
            raise ValueError('Incomplete example GTF. Inspect reference.log.')
        report = dict(sha256=sha(target), stable_gtf_sha256=gtf_hash(target), assembly=sha(folder / 'assembly.fa.gz'),
                      inventory=sha(manifest), original_table=original_hash, temporary_table=corrected_hash,
                      direct_script=sha(Path(__file__)), command=args,
                      transcripts=body.count(b'\ttranscript\t'), genes=body.count(b'\tgene\t'),
                      alignments={p.name: hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()
                                  for p in sorted((folder / 'original').glob('*.paf.gz'))})
        (result / 'comparison.json').write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    a = parser.parse_args()
    direct(a.runtime.resolve(strict=True), a.out.resolve())
