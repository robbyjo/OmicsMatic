"""Prepare a private Linux MEME Suite installation, or attest an existing one. Never redistributable here."""
import argparse
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request

RELEASES = {
    '4.12.0': ('meme_4.12.0', 21134349, '49ff80f842b59d328588acfcd1d15bf94c55fed661d22b0f95f37430cc363a06'),
    '5.5.4': ('meme-5.5.4', 53990145, 'cda6011c2b855bf2563c4e7a2c255e11e99b5b6e5e73736ff008942507580153'),
}
HISTORICAL = ('meme-chip', 'dreme', 'meme', 'fasta-get-markov', 'centrimo', 'tomtom', 'spamo', 'fimo')


def build(prefix, release, directory, data):
    if not hasattr(tarfile, 'data_filter'):
        raise FileNotFoundError('Use an updated Python 3 with tarfile data filters')
    required = ['make', 'cc', 'c++', 'perl', 'python3']
    if release == '4.12.0':
        required.append('python2.7')
    missing = [name for name in required if not shutil.which(name)]
    if missing:
        raise FileNotFoundError('Supply on PATH: ' + ', '.join(missing))
    python = shutil.which('python3')
    options = ['--with-python=' + python]
    if release == '4.12.0':
        options = ['--with-python=' + shutil.which('python2.7'), '--with-python3=' + python]
    env = dict(os.environ, CFLAGS='-fcommon -O2', CXXFLAGS='-fcommon -O2')
    with tempfile.TemporaryDirectory(dir=prefix.parent) as work:
        with tarfile.open(fileobj=io.BytesIO(data), mode='r:gz') as archive:
            archive.extractall(work, filter='data')
        src = Path(work) / directory
        subprocess.run(['./configure', '--prefix=' + str(prefix), '--enable-serial', *options],
                       cwd=src, env=env, check=True)
        # The historical configure replaces CFLAGS, including any environment -fcommon.
        # Set the compiler command at make time to preserve upstream GNU89 options.
        compat = ['CC=cc -fcommon'] if release == '4.12.0' else []
        subprocess.run(['make', '-j2', *compat], cwd=src, env=env, check=True)
        prefix.mkdir(mode=0o700)
        subprocess.run(['make', '-j2', *compat, 'install'], cwd=src, env=env, check=True)


def prepare(args):
    if not args.accept_academic:
        raise PermissionError('Read https://meme-suite.org/meme/doc/copyright.html and use --accept-academic only if authorized')
    if not sys.platform.startswith('linux') or not (args.archive or args.download):
        raise FileNotFoundError('Use Linux with --archive FILE or explicitly permit --download')
    prefix = args.prefix.absolute()
    stamp = prefix / 'runtime.tsv'
    if args.attest_existing:
        if not prefix.is_dir():
            raise FileNotFoundError('Point --prefix to an existing private installation')
        if os.path.lexists(stamp):
            raise ValueError('Existing runtime.tsv preserved. Use a separate prefix')
    elif os.path.lexists(prefix):
        raise ValueError('Choose a new --prefix or use --attest-existing for a verified installation')

    directory, length, checksum = RELEASES[args.release]
    url = f'https://meme-suite.org/meme/meme-software/{args.release}/{directory}.tar.gz'
    with (args.archive.open('rb') if args.archive else urllib.request.urlopen(url, timeout=120)) as stream:
        data = stream.read(length + 1)
    if len(data) != length or hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError('Archive checksum mismatch. Restore the original ' + url)
    if not args.attest_existing:
        build(prefix, args.release, directory, data)

    lines = [f'MEME\t{args.release}\t{checksum}']
    for name in HISTORICAL if args.release == '4.12.0' else ('streme',):
        exe = prefix / 'bin' / name
        if not exe.is_file() or not os.access(exe, os.X_OK):
            raise FileNotFoundError(f'Restore executable {exe}')
        if not exe.resolve().is_relative_to(prefix.resolve()):
            raise ValueError(f'{exe} points outside this installation')
        if name in ('meme-chip', 'dreme', 'streme'):
            flag = '--version' if name == 'streme' else '-version'
            version = subprocess.check_output([exe, flag], text=True, timeout=30).strip()
            if version != args.release:
                raise ValueError(f'{name} reported {version!r}, expected {args.release}')
        lines.append(f'bin/{name}\t{hashlib.sha256(exe.read_bytes()).hexdigest()}')
    with stamp.open('x', encoding='utf-8', newline='\n') as out:
        out.write('\n'.join(lines) + '\n')
    print('Prepared private MEME Suite', args.release, prefix)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--release', choices=RELEASES, required=True)
    p.add_argument('--prefix', type=Path, required=True, help='New private directory with an existing parent')
    p.add_argument('--accept-academic', action='store_true',
                   help='I accept the MEME Suite terms for authorized private academic research')
    p.add_argument('--attest-existing', action='store_true',
                   help='I confirm this prefix was independently built from the unmodified selected archive')
    source = p.add_mutually_exclusive_group()
    source.add_argument('--archive', type=Path)
    source.add_argument('--download', action='store_true')
    os.umask(0o077)
    try:
        prepare(p.parse_args())
    except (FileNotFoundError, PermissionError, urllib.error.URLError, TimeoutError) as e:
        print('SKIP3.', e, 'Restore prerequisites when permitted. Skip this analysis meanwhile.', file=sys.stderr)
        return 3
    except (OSError, subprocess.SubprocessError, tarfile.TarError, ValueError) as e:
        print('FAIL2.', e, 'Check the archive, build log, toolchain, PATH and PERL5LIB. Retry in a new prefix.', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
