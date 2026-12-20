# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the checked T1K v1.0.5 paired-FASTQ runtime in a new private directory."""
import argparse
import hashlib
import io
from pathlib import Path
import platform
import re
import subprocess
import sys
import tarfile
import urllib.request


URL = 'https://conda.anaconda.org/bioconda/linux-64/t1k-1.0.5-h43eeafb_0.tar.bz2'
PACKAGE = '277961a85b41749f52bcd518bc85ac019094de7222916cd509a6acad955aa363'
HASHES = {
    'run-t1k': '43a021c0a5794fe088814edfb38010760d3137ce4fb05c7b2fac4e59d1fb7d68',
    'analyzer': '51ee8bfa1fff2a8e911f692e00a38eb57e7f33833fe430a71a414cd677c33ea3',
    'fastq-extractor': '3a2eea18919f7a10ed6b08875b4255a248a1c76137086d4534b0b7fec19e4054',
    'genotyper': 'b37fc312cf19e7429d2aba13838af3b78af96423f8c0846a2b93527886523c57',
}


def install(out, archive):
    if platform.system() != 'Linux' or platform.machine() != 'x86_64':
        raise OSError('Use Linux x86-64 with Perl, libgcc, libstdc++ and zlib.')
    if not re.fullmatch(r'[/a-zA-Z0-9._-]+', str(out)) or not out.parent.is_dir():
        raise ValueError('Choose a simple absolute path without spaces under an existing private directory.')
    if out.exists():
        raise ValueError('Choose a new directory. Existing files were preserved.')
    with (archive.open('rb') if archive else urllib.request.urlopen(URL, timeout=120)) as source:
        payload = source.read(386201)
    if hashlib.sha256(payload).hexdigest() != PACKAGE:
        raise ValueError('Package checksum mismatch. Check the release and download.')
    with tarfile.open(fileobj=io.BytesIO(payload), mode='r:bz2') as package:
        files = {}
        for name, digest in HASHES.items():
            member = package.getmember('bin/' + name)
            if not member.isfile():
                raise ValueError('Missing runtime component ' + name)
            data = package.extractfile(member).read()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError('Unexpected component ' + name)
            files[name] = data
    out.mkdir(mode=0o700)
    created = []
    try:
        for name, data in files.items():
            path = out / name
            with path.open('xb') as dest:
                created.append(path)
                dest.write(data)
            path.chmod(0o700)
        for name in HASHES:
            cmd = [out / name] if name != 'run-t1k' else ['/usr/bin/perl', out / name]
            result = subprocess.run(cmd, cwd=out, capture_output=True, timeout=15,
                                    env={'PATH': '/usr/bin:/bin', 'LC_ALL': 'C'})
            text = result.stdout + result.stderr
            token = b'T1K v1.0.5-r199' if name == 'run-t1k' else name.encode()
            if token not in text or result.returncode in (126, 127) or result.returncode < 0:
                raise OSError('Cannot start ' + name + '. Check Perl and the required Linux libraries.')
    except BaseException:
        for path in created:
            path.unlink()
        out.rmdir()
        raise
    print('Verified T1K 1.0.5-r199. Supply --runtime', out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, help='Offline copy of the pinned Bioconda archive')
    parser.add_argument('--out', type=Path, required=True, help='New private runtime directory')
    args = parser.parse_args()
    try:
        install(args.out.resolve(), args.archive)
    except ValueError as error:
        print('FAIL2. Installation failed.', error, file=sys.stderr)
        sys.exit(2)
    except (OSError, subprocess.SubprocessError) as error:
        print('SKIP3. Installation unavailable. Skip genotyping. Check permissions, connectivity, '
              'available libraries and the offline archive.', error, file=sys.stderr)
        sys.exit(3)
