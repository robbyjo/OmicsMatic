"""Prepare a local Linux MashMap or BWA-MEME installation and its runtime.tsv receipt."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request


COMMIT = '28ea0b8cfde9ef1a726ea79d900995a87239ed19'
RELEASES = {
    'mashmap': ('3.1.1', 'https://codeload.github.com/marbl/MashMap/tar.gz/' + COMMIT,
                25919760, '6323f31d653160fac85c77443584bc1d9c5b1d812281b63de07a2459b952fca5'),
    'bwa-meme': ('1.0.4', 'https://conda.anaconda.org/bioconda/linux-64/bwa-meme-1.0.4-hd03093a_2.tar.bz2',
                 29409392, 'e546cf3a5adf983cfdb7478d5a1ee1f3c7d40a68e27c55f45a7900e858763d32'),
}


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def execute(argv, timeout):
    proc = subprocess.run(argv, capture_output=True, timeout=timeout, text=True, errors='replace')
    output = proc.stdout + '\n' + proc.stderr
    if proc.returncode:
        if proc.returncode in (126, 127, -4) or re.search(
                r'error while loading shared libraries|cannot find -l(?:gsl|z)|'
                r'(?:gsl/[^:]+|zlib\.h): No such file|Permission denied|'
                r'CMAKE_(?:MAKE_PROGRAM|CXX_COMPILER|C_COMPILER) (?:is not set|could not be found)',
                output, re.I):
            raise FileNotFoundError(f'Check the build tools, CPU, libraries and permissions. {output[-1200:]}')
        raise ValueError(f'{argv[0]} exited with code {proc.returncode}. {output[-1200:]}')
    return output


def build_mashmap(archive, work, install):
    if not shutil.which('cmake') or not shutil.which('bash'):
        raise FileNotFoundError('Supply CMake and bash on PATH')
    archive.extractall(work, filter='data')
    source = work / ('MashMap-' + COMMIT)
    build = work / 'build'
    execute(['cmake', '-S', source, '-B', build, '-DOPTIMIZE_FOR_NATIVE=OFF'], 300)
    execute(['cmake', '--build', build, '--target', 'mashmap', '-j2'], 3600)
    (install / 'bin').mkdir()
    shutil.copy2(build / 'bin/mashmap', install / 'bin/mashmap')
    shutil.copy2(source / 'LICENSE.txt', install / 'LICENSE.txt')


def receipt(tool, home, archive):
    version, _, _, checksum = RELEASES[tool]
    binaries = home / 'bin'
    if binaries.is_symlink():
        raise ValueError('Use a dedicated installation with its own bin directory')
    expected = {}
    if tool == 'bwa-meme':
        # The digest-verified Bioconda archive lists each binary, launcher and helper.
        paths = json.load(archive.extractfile('info/paths.json'))['paths']
        expected = {item['_path']: item['sha256'] for item in paths}
    required = set(expected) or {'bin/mashmap'}
    hashes = {}
    for path in sorted(binaries.iterdir()):
        if path.is_symlink():
            raise ValueError(f'Unexpected symlink {path}')
        if path.is_dir():
            continue
        key = 'bin/' + path.name
        if key not in required or not path.is_file():
            raise ValueError(f'Unexpected entry {path}. Use a dedicated installation')
        if not os.access(path, os.X_OK):
            raise PermissionError(f'Restore execute permission on {path}')
        hashes[key] = digest(path)
        if expected and hashes[key] != expected[key]:
            raise ValueError(f'{path} differs from the pinned Bioconda release')
    missing = required - hashes.keys()
    if missing:
        raise FileNotFoundError('Restore missing programs ' + ', '.join(sorted(missing)))

    flag = '--version' if tool == 'mashmap' else 'version'
    output = execute([binaries / tool, flag], 30)
    marker = version if tool == 'mashmap' else 'BWA-MEME v' + version
    if not re.search(r'(?<![\w.])' + re.escape(marker) + r'(?![\w.])', output):
        raise ValueError(f'Expected {marker}. Version output was {output[:300]!r}')
    lines = [f'{tool}\t{version}\t{checksum}']
    lines.extend(f'{name}\t{value}' for name, value in sorted(hashes.items()))
    with (home / 'runtime.tsv').open('x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def prepare(args):
    if not sys.platform.startswith('linux'):
        raise FileNotFoundError('Use Linux for these mapping tools')
    if args.tool == 'bwa-meme' and platform.machine() != 'x86_64':
        raise FileNotFoundError('The pinned Bioconda build requires x86-64 Linux')
    prefix = args.prefix.absolute()
    if args.attest_existing:
        if not args.archive:
            raise ValueError('--attest-existing requires the matching local --archive FILE')
        if prefix.is_symlink() or os.path.lexists(prefix / 'runtime.tsv'):
            raise ValueError('Use a dedicated directory without an existing runtime.tsv')
        if not prefix.is_dir():
            raise FileNotFoundError('Provide the existing installation prefix')
    elif os.path.lexists(prefix):
        raise ValueError('Choose a new --prefix. Existing files were preserved')
    elif not hasattr(tarfile, 'data_filter'):
        raise FileNotFoundError('Use a Python 3 installation with tarfile data filters')
    if not prefix.parent.is_dir():
        raise FileNotFoundError('Create a writable parent directory for --prefix')
    if not (args.archive or args.download):
        raise FileNotFoundError('Supply --archive FILE or explicitly authorize --download')

    version, url, length, checksum = RELEASES[args.tool]
    with (args.archive.open('rb') if args.archive else urllib.request.urlopen(url, timeout=120)) as stream:
        data = stream.read(length + 1)
    if len(data) != length or hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError('Archive size or SHA-256 mismatch. Restore the pinned archive from ' + url)
    with tarfile.open(fileobj=io.BytesIO(data), mode='r:*') as archive:
        if args.attest_existing:
            receipt(args.tool, prefix, archive)
        else:
            with tempfile.TemporaryDirectory(dir=prefix.parent) as work:
                install = Path(work) / 'install'
                install.mkdir(mode=0o700)
                if args.tool == 'mashmap':
                    build_mashmap(archive, Path(work), install)
                else:
                    members = [m for m in archive if m.name.startswith(('bin/', 'info/licenses/'))]
                    archive.extractall(install, members=members, filter='data')
                receipt(args.tool, install, archive)
                if os.path.lexists(prefix):
                    raise ValueError('Installation destination already exists')
                install.rename(prefix)
    print('Verified', args.tool, version, prefix / 'runtime.tsv')


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.exit(2, f'FAIL2. {message}. See --help and correct the options.\n')


def main():
    parser = Parser(description=__doc__, epilog=(
        'MashMap needs CMake, a C++17 toolchain, GSL and zlib development libraries. '
        'BWA-MEME needs x86-64 Linux with compatible libgcc, libstdc++ and zlib. '
        'Put the installed bin directory on PATH for BWA-MEME training.'))
    parser.add_argument('--tool', required=True, choices=RELEASES)
    parser.add_argument('--prefix', required=True, type=Path, help='New dedicated directory with a writable parent')
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--archive', type=Path, help='Local copy of the pinned release archive')
    source.add_argument('--download', action='store_true', help='Fetch the pinned release archive')
    parser.add_argument('--attest-existing', action='store_true', help=(
        'I confirm this prefix was installed from the unmodified local --archive. '
        'Only runtime.tsv will be added. MashMap source provenance relies on this confirmation.'))
    os.umask(0o077)
    try:
        prepare(parser.parse_args())
    except (FileNotFoundError, PermissionError, urllib.error.URLError, TimeoutError) as e:
        print('SKIP3.', e, 'Restore prerequisites if permitted. Otherwise skip this analysis.', file=sys.stderr)
        return 3
    except (OSError, ValueError, subprocess.SubprocessError, tarfile.TarError) as e:
        print('FAIL2.', e, 'Check release, toolchain and prefix. Retry in a new directory.', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
