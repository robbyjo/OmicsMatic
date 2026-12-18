"""Build a pinned private PanGenie runtime. No system installation or implicit network access."""
import argparse
import hashlib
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
    '2.1.0': ('8674d3ad0df1edaa177ea0bb0ab1f72b0aefe002', '048a69db6a3027e208d16e385b445f514c6f709a58aaebb221980024fb20664c'),
    '3.0.2': ('7c171f38d507ac967b45c868ce7c166e56cbf3b9', 'd1834e40e3e1d276566a3f86e08a1b5e1558f89c3ffe1dce3c78752aa4240929')
}


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def prepare(a):
    commit, expected = RELEASES[a.release]
    if os.path.lexists(a.out):
        raise ValueError('Choose a new --out')
    if not sys.platform.startswith('linux') or not (a.download or a.archive):
        raise FileNotFoundError('Use Linux with --archive FILE or explicitly allow --download')
    if a.archive and not a.archive.is_file():
        raise FileNotFoundError('Supply the original pinned source archive')
    if shutil.which('cmake') is None or shutil.which('c++') is None:
        raise FileNotFoundError('Install CMake and a C++ compiler if permitted')
    if subprocess.run(['pkg-config', '--exists', 'jellyfish-2.0']).returncode:
        raise FileNotFoundError('Supply the Jellyfish 2 development files and PKG_CONFIG_PATH')
    with tempfile.TemporaryDirectory(dir=a.out.parent) as name:
        temp = Path(name)
        archive = a.archive
        if a.download:
            archive = temp/'source.tar.gz'
            url = 'https://codeload.github.com/eblerjana/pangenie/tar.gz/' + commit
            with urllib.request.urlopen(url, timeout=120) as stream:
                archive.write_bytes(stream.read(16 * 1024 * 1024))
        if sha(archive) != expected:
            raise ValueError('Source checksum mismatch. Restore the exact tagged snapshot')
        source = temp/('pangenie-' + commit)
        with tarfile.open(archive) as t:
            for member in t:
                if not (member.isfile() or member.isdir()):
                    raise ValueError('Unexpected archive member')
                t.extract(member, temp, filter='data')
        targets = ['PanGenie'] + (['PanGenie-index'] if a.release == '3.0.2' else [])
        build = temp/'build'
        flags = '-O3 -DNDEBUG -include cstdint -include limits -include algorithm'
        subprocess.run(['cmake', '-S', source, '-B', build, '-DCMAKE_BUILD_TYPE=Release',
                        '-DCMAKE_BUILD_RPATH_USE_ORIGIN=ON', '-DCMAKE_CXX_FLAGS_RELEASE=' + flags], check=True)
        subprocess.run(['cmake', '--build', build, '-j', str(a.jobs), '--target', *targets], check=True)
        stage = temp/'runtime'
        stage.mkdir()
        shutil.copyfile(source/'LICENSE.md', stage/'LICENSE.md')
        lines = [f'PanGenie\t{a.release}\t{expected}']
        for binary in ['libPanGenieLib.so'] + targets:
            shutil.copy2(build/'src'/binary, stage/binary)
            lines.append(f'{sha(stage/binary)}\t{binary}')
        for binary in targets:
            help_run = subprocess.run([stage/binary, '-h'], capture_output=True, timeout=30)
            if b'PanGenie' not in help_run.stdout + help_run.stderr or help_run.returncode not in (0, 1):
                raise RuntimeError('Runtime check failed. Check Jellyfish library paths')
        (stage/'runtime.tsv').write_text('\n'.join(lines)+'\n')
        a.out.mkdir(mode=0o700)
        for f in sorted(stage.iterdir(), key=lambda x: x.name == 'runtime.tsv'):
            f.rename(a.out/f.name)
        print('Prepared', a.release, a.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--release', choices=RELEASES, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--jobs', type=int, choices=range(1, 17), default=2)
    source = p.add_mutually_exclusive_group()
    source.add_argument('--archive', type=Path)
    source.add_argument('--download', action='store_true')
    os.umask(0o077)
    try:
        prepare(p.parse_args())
    except (FileNotFoundError, PermissionError, urllib.error.URLError, TimeoutError) as e:
        print('SKIP3.', e, 'Restore prerequisites when permitted or skip this analysis.', file=sys.stderr)
        return 3
    except (OSError, subprocess.SubprocessError, tarfile.TarError, ValueError, RuntimeError) as e:
        print('FAIL2.', e, 'Check the archive, C++ toolchain and build log. Use a new directory.', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
