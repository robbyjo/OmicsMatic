"""Prepare exact unmodified upstream GLIMPSE binaries; never run an analysis.

Use a NEW private Linux x86_64 directory. Downloads require --allow-download;
otherwise supply every exact original filename in --offline-files. No system
package, WSL distribution, reference panel or user study input is installed.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import stat
import struct
import sys
import urllib.request

HERE = Path(__file__).resolve().parent
ACTION = ('Use a permitted Linux x86_64 AVX2 host and this exact setup/profile. '
          'Keep local WSL disabled. SKIP3/exit3 means an unavailable or forbidden '
          'prerequisite; skip dependent analysis and supply permitted downloads '
          'or complete exact offline files. FAIL2/exit2 means invalid inputs, '
          'integrity or capacity failure. Preserve the failed NEW directory and '
          'diagnose; never refresh identities, patch binaries or substitute '
          'editions. Setup completion is not an imputation result. Reference '
          'panels, genetic maps, genome build, sample selection and scientific '
          'settings must be provided explicitly for later analysis. Host/kernel '
          'and external files are not sealed, and hashes do not authenticate '
          'execution history or establish biological accuracy.')


class Unavailable(Exception):
    pass


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pairs(items):
    result = {}
    for key, value in items:
        require(key not in result, 'Duplicate JSON field: ' + key)
        result[key] = value
    return result


def load(path):
    raw = path.read_bytes()
    require(len(raw) <= 4000000, 'Complete metadata capacity exceeded')
    return json.loads(raw, object_pairs_hook=pairs)


def pin(path):
    before = path.stat(follow_symlinks=False)
    require(stat.S_ISREG(before.st_mode) and not path.is_symlink(), 'Require complete regular file')
    digest, count = hashlib.sha256(), 0
    with path.open('rb') as stream:
        while data := stream.read(65536):
            count += len(data)
            require(count <= 16000000, 'Complete binary capacity exceeded')
            digest.update(data)
    after = path.stat(follow_symlinks=False)
    stable = lambda s: (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns, s.st_mode, s.st_nlink)
    require(stable(before) == stable(after) and count == before.st_size, 'File changed during complete hashing')
    return dict(bytes=count, sha256=digest.hexdigest())


def elf(path):
    raw = path.read_bytes()
    require(len(raw) >= 64 and raw[:6] == b'\x7fELF\x02\x01', 'Require original ELF64 little-endian executable')
    require(struct.unpack_from('<HH', raw, 16) == (2, 62), 'Require x86_64 ET_EXEC')
    offset = struct.unpack_from('<Q', raw, 32)[0]
    size, count = struct.unpack_from('<HH', raw, 54)
    require(size == 56 and 0 < count <= 100 and offset >= 64 and offset + size * count <= len(raw),
            'Invalid complete ELF program-header table')
    require(all(struct.unpack_from('<I', raw, offset + size * i)[0] != 3 for i in range(count)),
            'Qualified original static binary must have no PT_INTERP')


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write('\n')


def prepare(edition, destination, offline, allow_download):
    if platform.system() != 'Linux' or platform.machine() not in ('x86_64', 'amd64'):
        raise Unavailable('Original GLIMPSE profile requires Linux x86_64; keep local WSL disabled')
    try:
        cpu = Path('/proc/cpuinfo').read_text()
    except OSError as error:
        raise Unavailable('Cannot establish required AVX2 host capability') from error
    if not any(line.startswith('flags') and 'avx2' in line.split() for line in cpu.splitlines()):
        raise Unavailable('Qualified original release profile requires an AVX2 host')
    require(allow_download != (offline is not None), 'Choose explicit permitted download or exact offline files')
    profile_file = HERE / 'PROFILES.json'
    profiles = load(profile_file)
    if edition not in profiles['profiles']:
        raise Unavailable('Require explicit original edition1.1.1 or2.0.1; no author-version inference')
    selected = profiles['profiles'][edition]
    require(destination.is_absolute() and destination == Path(os.path.normpath(destination)), 'Require absolute normalized NEW root')
    require(destination.parent.resolve(strict=True) == destination.parent, 'Require canonical existing parent')
    if offline is not None:
        if not offline.is_dir():
            raise Unavailable('Offline prerequisite directory is unavailable')
        offline = offline.resolve(strict=True)
    old_umask = os.umask(0o077)
    owned = None
    try:
        destination.mkdir(mode=0o700)
        owned = destination
        (owned / 'WARNINGS.md').write_text('SETUP ONLY - NO ANALYSIS\n\n' + ACTION + '\n', encoding='utf8')
        (owned / 'bin').mkdir(mode=0o700)
        license_name = selected['license']['file']
        require(pin(HERE / license_name) == {k: selected['license'][k] for k in ['bytes', 'sha256']},
                'Packaged upstream license differs')
        (owned / license_name).write_bytes((HERE / license_name).read_bytes())
        (owned / 'PROFILES.json').write_bytes(profile_file.read_bytes())
        executables = {}
        for role, record in sorted(selected['executables'].items()):
            name = record['file']
            require(Path(name).name == name and name.startswith('GLIMPSE') and name.endswith('_static'), 'Unsafe upstream filename')
            target = owned / 'bin' / name
            if offline is not None:
                source = offline / name
                if not source.is_file():
                    raise Unavailable('Missing required complete offline file: ' + name)
                expected = {k: record[k] for k in ['bytes', 'sha256']}
                require(pin(source) == expected, 'Original offline file identity differs: ' + name)
                with source.open('rb') as inp, target.open('xb') as out:
                    shutil.copyfileobj(inp, out, 65536)
            else:
                request = urllib.request.Request(record['url'], headers={'User-Agent': 'OmicsMatic-original-GLIMPSE-setup'})
                try:
                    with urllib.request.urlopen(request, timeout=45) as inp, target.open('xb') as out:
                        count = 0
                        while data := inp.read(65536):
                            count += len(data)
                            require(count <= record['bytes'], 'Original download exceeds complete pinned size')
                            out.write(data)
                except (OSError, TimeoutError) as error:
                    raise Unavailable('Original binary download unavailable; supply exact offline file: ' + name) from error
            expected = {k: record[k] for k in ['bytes', 'sha256']}
            require(pin(target) == expected, 'Complete original binary SHA256 differs: ' + name)
            elf(target)
            target.chmod(0o500)
            executables[role] = dict(path=str(target), **expected)
        complete = dict(schema_version=1, status='PREPARED_ORIGINAL_GLIMPSE_RUNTIME_ONLY', tool='GLIMPSE',
                        edition=edition, profile_sha256=pin(profile_file)['sha256'], source_commit=selected['source_commit'],
                        original_binary_patches=False, analysis_performed=False,
                        binary_source_build_reproduced=False, executables=executables)
        write(owned / 'COMPLETED.json', complete)
        write(owned / 'runtime-binding.json', dict(schema_version=1, tool='GLIMPSE', edition=edition,
              root=str(owned), profile_sha256=pin(profile_file)['sha256'], setup_completed=pin(owned / 'COMPLETED.json'),
              executables=executables))
        return owned / 'runtime-binding.json'
    except Exception as error:
        if owned is not None:
            code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
            write(owned / 'FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2', cause=str(error),
                  analysis_performed=False, complete_runtime=False, required_action=ACTION))
            with (owned / 'WARNINGS.md').open('a', encoding='utf8') as stream:
                stream.write('\n' + ('SKIP3 - PREREQUISITE UNAVAILABLE: ' if code == 3 else 'FAIL2 - INCOMPLETE RUNTIME: ') + str(error) + '\n')
        raise
    finally:
        os.umask(old_umask)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--edition', required=True)
    parser.add_argument('--out', type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--allow-download', action='store_true')
    group.add_argument('--offline-files', type=Path)
    args = parser.parse_args()
    try:
        binding = prepare(args.edition, args.out, args.offline_files, args.allow_download)
        print('PREPARED ORIGINAL GLIMPSE PREREQUISITES ONLY: ' + str(binding) + '\n' + ACTION)
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
        print(('SKIP3 - PREREQUISITE UNAVAILABLE: ' if code == 3 else 'FAIL2 - NO COMPLETE RUNTIME: ')
              + str(error) + '\n' + ACTION, file=sys.stderr)
        sys.exit(code)
