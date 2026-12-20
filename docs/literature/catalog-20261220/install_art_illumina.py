# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the official NIEHS ART Illumina 2.5.8 binary and GPLv3.txt privately.

Use Python 3.11+ on x86-64 Linux or Windows. Supply --archive for an offline
installation. Without it the installer retrieves the matching NIEHS archive.
Release notes and source: https://www.niehs.nih.gov/research/resources/software/biostatistics/art
"""
import argparse
import hashlib
import http.client
import io
import os
from pathlib import Path
import platform
import subprocess
import sys
import tarfile
import urllib.request
import zipfile


# Official MountRainier archives dated 2016.06.05. Both binaries report June 7.
RELEASES = {
    'Linux': (
        'https://www.niehs.nih.gov/sites/default/files/2024-02/artbinmountrainier2016.06.05linux64.tgz',
        11596460, 'e9c91c226ba9f42556182e921e4cf55d86915e3c9316eff27d9b01fac0a725a4',
        'art_illumina', '279c6dfbde61500df632cd7970b3bd6ea6b02b69d35d15970019ab09eb55d6df'),
    'Windows': (
        'https://www.niehs.nih.gov/sites/default/files/2024-02/artbinmountrainier2016.06.05win64.zip',
        5834847, '66e04f11b4cd03877beb9e47d44870bdb8087bf70928307ab3b3e26d7930ba63',
        'art_illumina.exe', 'f93b8adfa8769e25d1de6f8947548300d86c5cb2fb7ae9b059d8dedef656c7b6'),
}
LICENSE_HASH = '8ceb4b9ee5adedde47b31e975c1d90c73ad27b6b165a1dcd80c7c545eb65b903'
BANNER = b'Q Version 2.5.8 (June 7, 2016)'


def components(system, archive):
    url, size, checksum, program, binary_hash = RELEASES[system]
    if archive is None:
        request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-Validation/1.0'})
        source = urllib.request.urlopen(request, timeout=120)
    else:
        source = archive.open('rb')
    with source:
        data = source.read(size + 1)
    if len(data) != size or hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError('Unexpected archive. Check the platform and download the original file from ' + url)

    # Read only the two named members. Never unpack paths or links from the archive.
    expected = {'GPLv3.txt': LICENSE_HASH, program: binary_hash}
    if system == 'Windows':
        with zipfile.ZipFile(io.BytesIO(data)) as package:
            files = {name: package.read('art_bin_MountRainier/' + name) for name in expected}
    else:
        files = {}
        with tarfile.open(fileobj=io.BytesIO(data), mode='r:gz') as package:
            for name in expected:
                member = package.getmember('./art_bin_MountRainier/' + name)
                if not member.isfile():
                    raise ValueError('Expected a regular file for ' + name)
                with package.extractfile(member) as stream:
                    files[name] = stream.read()
    for name, digest in expected.items():
        if hashlib.sha256(files[name]).hexdigest() != digest:
            raise ValueError('Unexpected content in ' + name + '. Verify the official ART release.')
    return program, files


def install(out, archive):
    system = platform.system()
    if sys.version_info < (3, 11) or system not in RELEASES or platform.machine().lower() not in ('x86_64', 'amd64'):
        raise OSError('Use Python 3.11 or later on x86-64 Linux or Windows.')
    out = out.absolute()
    if os.path.lexists(out) or not out.parent.is_dir():
        raise ValueError('Choose a new directory under an existing private folder. Existing paths are preserved.')
    program, files = components(system, archive)
    out.mkdir(mode=0o700)
    created = []
    try:
        for name, data in files.items():
            path = out / name
            with path.open('xb') as dest:
                created.append(path)
                dest.write(data)
            if system == 'Linux':
                path.chmod(0o700 if name == program else 0o600)
            if path.read_bytes() != data:
                raise OSError('Readback failed for ' + name + '. Check the filesystem.')
        env = {'LC_ALL': 'C'}
        if system == 'Windows':
            if not os.environ.get('SystemRoot'):
                raise OSError('Restore the Windows SystemRoot environment setting.')
            env['SystemRoot'] = os.environ['SystemRoot']
        result = subprocess.run([out / program, '-h'], cwd=out, stdin=subprocess.DEVNULL, env=env,
                                capture_output=True, timeout=15)
        # ART uses the usage-error path for explicit help and normally exits 1.
        text = result.stdout + result.stderr
        if result.returncode not in (0, 1) or BANNER not in text or b'--help' not in text:
            raise OSError('Cannot verify ART Illumina 2.5.8. Check the platform and execution permissions.')
    except BaseException:
        for path in created:
            path.unlink(missing_ok=True)
        out.rmdir()
        raise
    print('Verified ART Illumina 2.5.8 and GPLv3.txt in', out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path, help='New private runtime directory')
    parser.add_argument('--archive', type=Path, help='Local NIEHS MountRainier 2016.06.05 Linux64 TGZ or Win64 ZIP')
    args = parser.parse_args()
    try:
        install(args.out, args.archive)
    except (ValueError, tarfile.TarError, zipfile.BadZipFile) as exc:
        print('FAIL2. Installation failed.', exc, file=sys.stderr)
        sys.exit(2)
    except (OSError, subprocess.SubprocessError, http.client.HTTPException) as exc:
        print('SKIP3. Installation unavailable. Skip simulation. Check permissions and connectivity, '
              'or supply the official archive with --archive.', exc, file=sys.stderr)
        sys.exit(3)
