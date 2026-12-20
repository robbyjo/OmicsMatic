# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the pinned RTG Tools no-JRE release in a new private directory.

Use Python 3.11 or later. Supply --archive for offline installation. Otherwise
the official GitHub release will be downloaded. If installation is prohibited,
skip the analysis. Java is required separately to execute the RTG commands.
"""
import argparse
import errno
import hashlib
import http.client
import io
import os
from pathlib import Path
import sys
import urllib.request
import zipfile


# RealTimeGenomics/rtg-tools release assets. Preserve the upstream license with RTG.jar.
RELEASES = {
    '3.12.1': {
        'bytes': 5433158,
        'archive': '5efc8cb1a44019b97dce8d324e3a0b3dc3328d022fc9db13c80b09996757c4aa',
        'RTG.jar': 'fe560a3f2c939f2011e2b10d9dbece657aa45974cc78d3dcc25fd37233aa37b4',
        'LICENSE.txt': 'cc582dfe2e75d4e07ff2023e239f5ea88d6edf27cf2b2067baf45816f2954b20',
    },
    '3.8.4': {
        'bytes': 4782071,
        'archive': 'ad92b29333799f3e3313199a7ff800b10fba75d88d84503358d44fe9e6dfc488',
        'RTG.jar': 'd65156aa7958f167f22a0f67f5a01cba869943f31fb0f2118b101b05c984be73',
        'LICENSE.txt': '1d17d7974990a1ed516fd4bc26cf7756b4914af3bb6e74a0bc19635a7fecea49',
    },
}


class Unavailable(Exception):
    pass


def components(version, archive):
    release = RELEASES[version]
    url = ('https://github.com/RealTimeGenomics/rtg-tools/releases/download/'
           f'{version}/rtg-tools-{version}-nojre.zip')
    limit = release['bytes'] + 1
    if archive is None:
        request = urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-Validation/1.0'})
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                data = response.read(limit)
        except (OSError, http.client.HTTPException) as exc:
            raise Unavailable('Check network access or supply the official ZIP with --archive. ' + url) from exc
    else:
        if not archive.exists():
            raise Unavailable('Supply the matching no-JRE ZIP with --archive. ' + url)
        if not archive.is_file():
            raise ValueError('Use a regular file for --archive.')
        with archive.open('rb') as source:
            data = source.read(limit)
    if len(data) != release['bytes'] or hashlib.sha256(data).hexdigest() != release['archive']:
        raise ValueError('Wrong archive size or SHA-256. Verify --version and obtain the original ZIP from ' + url)

    # Never extract paths from the ZIP. Verify the complete archive before opening it.
    files = {}
    with zipfile.ZipFile(io.BytesIO(data)) as package:
        for name in ('LICENSE.txt', 'RTG.jar'):
            content = package.read(f'rtg-tools-{version}/{name}')
            if hashlib.sha256(content).hexdigest() != release[name]:
                raise ValueError('Unexpected SHA-256 for ' + name + '. Check the RTG release.')
            files[name] = content
    return files


def install(version, archive, out):
    if sys.version_info < (3, 11):
        raise Unavailable('Use Python 3.11 or later.')
    if os.path.lexists(out) or not out.parent.is_dir():
        raise ValueError('Choose a new --out directory under an existing private folder.')
    files = components(version, archive)
    out.mkdir(mode=0o700)
    created = []
    try:
        for name, content in files.items():
            path = out / name
            with path.open('xb') as target:
                created.append(path)
                target.write(content)
            if path.read_bytes() != content:
                raise ValueError('Readback failed for ' + name + '. Check disk space and filesystem integrity.')
    except BaseException:
        for path in created:
            path.unlink(missing_ok=True)
        out.rmdir()
        raise
    print(f'Verified RTG Tools {version} in {out}. Keep LICENSE.txt with RTG.jar.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', default='3.12.1', choices=RELEASES, help='RTG release (default 3.12.1)')
    parser.add_argument('--archive', type=Path, help='Official no-JRE ZIP for the selected version')
    parser.add_argument('--out', required=True, type=Path, help='New private runtime directory')
    args = parser.parse_args()
    try:
        install(args.version, args.archive, args.out)
    except Unavailable as exc:
        print('SKIP3. Installation unavailable. Skip RTG analysis.', exc, file=sys.stderr)
        return 3
    except OSError as exc:
        if exc.errno in (errno.EACCES, errno.EPERM, errno.EROFS, errno.ENOENT):
            print('SKIP3. Skip RTG analysis. Check permissions and input paths. '
                  'Install only where allowed.', exc, file=sys.stderr)
            return 3
        print('FAIL2. Installation failed. Check disk space and use a new --out directory.', exc, file=sys.stderr)
        return 2
    except (ValueError, zipfile.BadZipFile, KeyError) as exc:
        print('FAIL2. Installation failed.', exc, file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
