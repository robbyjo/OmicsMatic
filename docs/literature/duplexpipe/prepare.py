#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the private P036 DuplexPipe dependencies on Linux x86-64."""
import argparse
import ctypes
import errno
import hashlib
import http.client
import io
import json
import os
from pathlib import Path
import platform
import shutil
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request


MANIFEST = '1cde723891e2dcdfbe7c5f8f3d80c83cc1d220213a37af3307ccb68f903800c4'
ARCHIVES = {
    'sambamba.tar.bz2': {'bin/sambamba': 'bin/sambamba'},
    'ldc.tar.bz2': {
        'lib/libphobos2-ldc-shared.so.2.0.98': 'lib/libphobos2-ldc-shared.so.98',
        'lib/libdruntime-ldc-shared.so.2.0.98': 'lib/libdruntime-ldc-shared.so.98',
    },
}


def sources():
    records = json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    canonical = json.dumps(records, sort_keys=True, separators=(',', ':')).encode()
    if hashlib.sha256(canonical).hexdigest() != MANIFEST:
        raise ValueError('Restore the original sources.json beside prepare.py')
    return records


def read_source(record, archive_dir):
    name, length = record['name'], record['bytes']
    if archive_dir is not None:
        path = archive_dir / name
        if not path.is_file():
            raise FileNotFoundError(f'Supply the original file {path}')
        stream = path.open('rb')
    else:
        stream = urllib.request.urlopen(record['source'], timeout=120)
    with stream:
        data = stream.read(length + 1)
    if len(data) != length or hashlib.sha256(data).hexdigest() != record['sha256']:
        raise ValueError(f'Size or SHA-256 mismatch for {name}. Restore it from {record["source"]}')
    return data


def extract(name, data, stage):
    pending = ARCHIVES[name].copy()
    with tarfile.open(fileobj=io.BytesIO(data), mode='r|bz2') as archive:
        for member in archive:
            if member.name not in ARCHIVES[name]:
                continue
            if not member.isfile() or member.size <= 0 or member.name not in pending:
                raise ValueError(f'Invalid or repeated archive member {member.name}')
            target = stage / pending.pop(member.name)
            with archive.extractfile(member) as source, target.open('xb') as dest:
                shutil.copyfileobj(source, dest)
            if target.stat().st_size != member.size:
                raise ValueError(f'Incomplete archive member {member.name}')
    if pending:
        raise ValueError(f'Missing archive members in {name}: {sorted(pending)}')


def publish(stage, prefix):
    # Linux renameat2 with RENAME_NOREPLACE prevents a racing empty directory
    # from being overwritten between initial validation and publication.
    rename = getattr(ctypes.CDLL(None, use_errno=True), 'renameat2', None)
    if rename is None:
        raise FileNotFoundError('Use Linux with libc support for renameat2')
    rename.argtypes = (ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint)
    rename.restype = ctypes.c_int
    at_fdcwd, no_replace = -100, 1
    if rename(at_fdcwd, os.fsencode(stage), at_fdcwd, os.fsencode(prefix), no_replace):
        code = ctypes.get_errno()
        raise OSError(code, os.strerror(code), str(prefix))


def prepare(args):
    prefix = args.prefix.absolute()
    if os.path.lexists(prefix):
        raise FileExistsError(f'Existing prefix preserved. Choose a new --prefix instead of {prefix}')
    if not prefix.parent.is_dir():
        raise FileNotFoundError(f'Create a writable parent directory for {prefix}')
    if sys.platform != 'linux' or platform.machine() != 'x86_64':
        raise FileNotFoundError('Use a Linux x86-64 host for the pinned binaries')
    if args.archive_dir is None and not args.download:
        raise FileNotFoundError('Supply --archive-dir DIR or authorize --download explicitly')

    records = sources()
    with tempfile.TemporaryDirectory(dir=prefix.parent, prefix='.duplexpipe-') as tmp:
        stage = Path(tmp) / 'install'
        stage.mkdir()
        (stage / 'bin').mkdir()
        (stage / 'lib').mkdir()
        if args.comparison:
            (stage / 'author').mkdir()
        for record in records:
            name = record['name']
            comparison = name.startswith('bin_')
            if comparison and not args.comparison:
                continue
            data = read_source(record, args.archive_dir)
            if name in ARCHIVES:
                extract(name, data, stage)
            else:
                if comparison:
                    target = stage / 'author' / name.removeprefix('bin_')
                elif name == 'mosdepth':
                    target = stage / 'bin' / name
                else:
                    target = stage / name
                with target.open('xb') as dest:
                    dest.write(data)
        for binary in ('mosdepth', 'sambamba'):
            (stage / 'bin' / binary).chmod(0o700)
        publish(stage, prefix)
    print(f'Installed verified P036 dependencies in {prefix}')
    print('Add its bin directory to PATH and its lib directory to LD_LIBRARY_PATH for this run.')
    if args.comparison:
        print(f'Set UPSTREAM to {prefix / "author"} for the independent comparison.')


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.exit(2, f'FAIL2. {message}. See --help and correct the options.\n')


def main():
    parser = Parser(description=__doc__, epilog=(
        'Includes fgbio 2.2.1, mosdepth 0.3.5, Sambamba 1.0 and its LDC shared libraries. '
        'Supply the other runtime dependencies separately as described in duplexpipe.md.'))
    parser.add_argument('--prefix', required=True, type=Path, help='New private installation directory')
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--archive-dir', type=Path, help='Flat directory of files named in sources.json')
    source.add_argument('--download', action='store_true', help='Allow downloading the pinned files')
    parser.add_argument('--comparison', action='store_true', help='Also install four original study scripts')
    args = parser.parse_args()
    os.umask(0o077)
    try:
        prepare(args)
        return 0
    except (FileNotFoundError, PermissionError, urllib.error.URLError, TimeoutError,
            ConnectionError, http.client.HTTPException) as error:
        print(f'SKIP3. {error}. Restore authorized sources and permissions or skip the analysis.',
              file=sys.stderr)
        return 3
    except (OSError, ValueError, tarfile.TarError) as error:
        if isinstance(error, OSError) and error.errno in (errno.EROFS, errno.ENOSYS):
            print(f'SKIP3. {error}. Use a supported, writable filesystem or skip the analysis.',
                  file=sys.stderr)
            return 3
        print(f'FAIL2. {error}. Check sources.json and storage, then retry with a new --prefix.',
              file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
