"""Run the GCTB 2.5.5 tutorial LD construction and annotated fit on its public data."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request
import zipfile


URL = 'https://gctbhub.cloud.edu.au/software/gctb/download/gctb_2.5.5_Linux.zip'
ARCHIVE_SHA = 'ccc2752e1bc0d4a210bd9592d07c44468891677f8b2d5fc0a37aa2119c24c61f'
BINARY_SHA = '649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346'


class Unavailable(Exception):
    pass


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def setup(directory):
    executable = directory / 'gctb'
    if executable.is_file():
        require(digest(executable) == BINARY_SHA, 'Existing provider bytes differ')
        return executable
    require(not directory.exists(), 'Use a fresh private provider directory')
    with urllib.request.urlopen(URL, timeout=60) as response:
        data = response.read(2294270)
    require(len(data) == 2294269 and hashlib.sha256(data).hexdigest() == ARCHIVE_SHA,
            'Official 2.5.5 archive identity differs')
    with tempfile.TemporaryDirectory(dir=directory.parent) as stage:
        dest = Path(stage) / 'provider'
        dest.mkdir(mode=0o700)
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            for name in ['LICENSE', 'README', 'gctb']:
                (dest / name).write_bytes(archive.read('gctb_2.5.5_Linux/' + name))
        require(digest(dest / 'gctb') == BINARY_SHA, 'Provider bytes differ')
        (dest / 'gctb').chmod(0o700)
        dest.rename(directory)
    return executable


def restore(receipt_path, keys, dest):
    receipt = json.loads(receipt_path.read_bytes())
    require(receipt['status'] == 'PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK',
            'Verified reference receipt required')
    for key in keys:
        item = receipt['files'][key]
        path = dest / Path(key).name
        require(not path.exists() and item['uri'].startswith('gs://fhs-data/joehanes/omicsmatic/references/')
                and item['generation'].isdigit(), 'Unexpected reference destination or generation')
        try:
            subprocess.run(['gcloud', 'storage', 'cp', item['uri'] + '#' + item['generation'], str(path)],
                           timeout=120, check=True)
        except subprocess.CalledProcessError as failure:
            raise Unavailable('GCS object unavailable. Check access to the exact generation in the receipt.') from failure
        require(path.stat().st_size == item['bytes'] and digest(path) == item['sha256'], 'Restore identity differs')


def report_undefined_sd(table_path):
    with table_path.open() as table:
        require(table.readline().split() == ['Parameter', 'Annotation', 'Mean', 'SD', 'PostProbAboveZero'],
                'Unexpected original annotation parameter header')
        for row in table:
            parameter, annotation, _, sd, _ = row.split()
            if sd.lower() in {'nan', '-nan', '+nan'}:
                print(f'WARNING: original fit.parSetRes has {parameter} {annotation} SD={sd}. '
                      'Exclude this annotation uncertainty estimate. For scoring, run the Java '
                      '--fit-weights workflow and verify the complete SNP output.', file=sys.stderr)


def run(provider, original, derived, output):
    if platform.system() != 'Linux' or platform.machine() != 'x86_64' or not shutil.which('gcloud'):
        raise Unavailable('Use an authorized Linux x86_64 host with gcloud and read access to the reference bundle.')
    import resource
    require(shutil.disk_usage(output.parent).free > 4 * 1024**3, '4 GiB of workspace required')
    os.umask(0o077)
    output.mkdir()
    data = output / 'data'
    data.mkdir()
    executable = setup(provider)
    restore(original, ['tutorial/data/1000G_eur_chr22.' + ext for ext in ['bed', 'bim', 'fam']]
            + ['tutorial/data/ref_b37_1588blocks.pos'], data)
    restore(derived, ['control-inputs-v2/tutorial/data/' + name for name in ['sim.ma', 'causal_anno.txt']], data)
    env = dict(PATH='/usr/bin:/bin', HOME=str(Path.home()), LANG='C', LC_ALL='C',
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    steps = {
        'block': ['--bfile', 'data/1000G_eur_chr22', '--make-block-ldm',
                  '--block-info', 'data/ref_b37_1588blocks.pos', '--out', 'ldm'],
        'eigen': ['--ldm', 'ldm', '--gwas-summary', 'data/sim.ma', '--make-ldm-eigen', '--out', 'ldm'],
        'fit': ['--gwas-summary', 'data/sim.ma', '--ldm-eigen', 'ldm', '--sbayes', 'RC',
                '--annot', 'data/causal_anno.txt', '--out', 'fit'],
    }
    for label, args in steps.items():
        cmd = [str(executable), *args]
        print('Starting', label, flush=True)
        def limits():
            os.nice(15)
            os.sched_setaffinity(0, [min(os.sched_getaffinity(0))])
            resource.setrlimit(resource.RLIMIT_AS, (32 * 1024**3,) * 2)
            resource.setrlimit(resource.RLIMIT_FSIZE, (1024**3,) * 2)
        with (output / (label + '.stdout')).open('xb') as out, (output / (label + '.stderr')).open('xb') as err:
            proc = subprocess.run(cmd, cwd=output, env=env, stdin=subprocess.DEVNULL,
                                  stdout=out, stderr=err, timeout=1800, preexec_fn=limits)
        stdout = (output / (label + '.stdout')).read_text()
        stderr = (output / (label + '.stderr')).read_text()
        record = dict(arguments=args, exit=proc.returncode, stderr=stderr, stdout_sha256=digest(output / (label + '.stdout')))
        (output / (label + '.json')).write_text(json.dumps(record, indent=2) + '\n')
        print(label, json.dumps(record), stdout[-800:], flush=True)
        require(proc.returncode == 0 and not stderr.strip() and 'Error:' not in stdout and 'Analysis finished:' in stdout,
                'Original ' + label + ' failed. Inspect both original logs.')
        if label == 'fit':
            require('MCMC cycles completed.' in stdout and (output / 'fit.snpRes').is_file(), 'Incomplete RC fit')
            report_undefined_sd(output / 'fit.parSetRes')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ['provider', 'original', 'derived', 'output']:
        parser.add_argument('--' + argument, type=Path, required=True)
    args = parser.parse_args()
    try:
        run(args.provider.resolve(), args.original.resolve(), args.derived.resolve(), args.output.resolve())
    except (Unavailable, PermissionError, FileNotFoundError, urllib.error.URLError) as exc:
        print('SKIP3: analysis skipped. Supply the permitted prerequisites and use a new output directory.',
              exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError, zipfile.BadZipFile, KeyError) as exc:
        print('FAIL2: tutorial incomplete. Inspect the original step logs, correct the cause and rerun into a new directory.',
              exc, file=sys.stderr)
        sys.exit(2)
