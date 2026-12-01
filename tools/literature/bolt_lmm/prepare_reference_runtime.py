"""Prepare an exact, unmodified, private BOLT-LMM Linux runtime.

Download/install is an explicit separate action. This never runs an association
analysis and never extracts the distribution's participant/example data. Version
2.1 requires the already-established academic noncommercial use to be explicit.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import subprocess
import sys
import tarfile
import urllib.error
import urllib.request

PROFILE = 'BOLT_LMM_UNMODIFIED_DISTRIBUTIONS_X64_V1'
DEFAULT_LOCK = Path(__file__).resolve().with_name('source-lock.json')
if not DEFAULT_LOCK.is_file():
    DEFAULT_LOCK = Path(__file__).resolve().parents[3] / 'src/main/resources/org/jlinalg/omics/bolt-lmm-workflow/source-lock.json'
ACTION = ('SKIP3/exit3: skip dependent analyses; use a permitted Linux x86_64 host with the exact selected edition, '
          'acknowledge academic noncommercial use for the historical2.1 binary, and retry a NEW output path. '
          'FAIL2/exit2: no prepared runtime is admitted; inspect FAILURE.json and the original help traces, correct '
          'integrity/capacity/process problems, and retry NEW paths. Keep local WSL disabled. '
          'No analysis is executed. Do not redistribute the private historical binary or downloaded archives.')


class Unavailable(Exception):
    """Missing, forbidden or unsupported prerequisite."""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream:
        stream.write(json.dumps(value, indent=2, ensure_ascii=False) + '\n')


def pin(path):
    before = path.stat()
    require(path.is_file() and not path.is_symlink(), 'Require a regular unlinked file: ' + str(path))
    with path.open('rb') as stream:
        sha = hashlib.file_digest(stream, 'sha256').hexdigest()
    after = path.stat()
    require((before.st_size, before.st_mtime_ns, before.st_ino) == (after.st_size, after.st_mtime_ns, after.st_ino),
            'File changed during complete fingerprint: ' + str(path))
    return dict(bytes=after.st_size, sha256=sha)


def load_lock(path):
    lock = json.loads(path.read_bytes())
    require(lock['schema_version'] == 1 and lock['profile'] == PROFILE, 'Unexpected BOLT distribution lock')
    require(set(lock['editions']) == {'2.1', '2.3.4'}, 'Require both declared historical editions')
    require(lock['runtime_system'] == 'Linux' and lock['runtime_architecture'] == 'x86_64', 'Unexpected runtime platform')
    for edition, row in lock['editions'].items():
        expected = {'bolt', 'license.txt'} | ({'lib/libiomp5.so'} if edition == '2.3.4' else set())
        require(set(row['runtime_files']) == expected, 'Unexpected runtime dependency set')
        archive = lock['archives'][row['archive_key']]
        expected_url = ('https://storage.googleapis.com/broad-alkesgroup-public/BOLT-LMM/downloads/old/BOLT-LMM_v'
                        + edition + '.tar.gz?generation=' + archive['generation'])
        require(archive['url'] == expected_url and archive['root'] == 'BOLT-LMM_v' + edition, 'Unexpected archive origin/root')
    return lock


def correct_banner(text, edition):
    return re.search(r'BOLT-LMM, v' + re.escape(edition) + r'(?![0-9.])', text) is not None


def fetch(archive, destination):
    request = urllib.request.Request(archive['url'], headers={'Accept-Encoding': 'identity', 'User-Agent': 'OmicsMatic-BOLT-explicit-preparation'})
    try:
        response = urllib.request.urlopen(request, timeout=60)
    except (PermissionError, urllib.error.HTTPError) as error:
        if isinstance(error, PermissionError) or error.code in (401, 403, 404, 410):
            raise Unavailable('Exact permitted archive unavailable: ' + archive['url']) from error
        raise
    with response, destination.open('xb') as stream:
        require(response.status == 200 and response.headers.get('x-goog-generation') == archive['generation'],
                'Archive generation/status differs')
        require('crc32c=' + archive['crc32c_base64'] in response.headers.get('x-goog-hash', ''), 'Provider CRC32C metadata differs')
        count = 0
        while True:
            block = response.read(1048576)
            if not block:
                break
            count += len(block)
            require(count <= archive['bytes'], 'Archive exceeds the complete declared byte count')
            stream.write(block)
    require(pin(destination) == {k: archive[k] for k in ['bytes', 'sha256']}, 'Full downloaded archive fingerprint differs')


def extract(archive_path, specification, files, destination):
    """Read the full member table; extract only locked regular files, never extractall."""
    require(pin(archive_path) == {k: specification[k] for k in ['bytes', 'sha256']}, 'Full local archive fingerprint differs')
    seen, captured = set(), {}
    with tarfile.open(archive_path, 'r:gz') as archive:
        for member in archive:
            name = member.name.rstrip('/')
            path = PurePosixPath(name)
            require(name and path.as_posix() == name and not path.is_absolute() and '..' not in path.parts and '\\' not in name
                    and not any(ord(c) < 32 or ord(c) == 127 for c in name), 'Unsafe archive member')
            require(name not in seen and path.parts[0] == specification['root'], 'Duplicate/unexpected archive member/root')
            seen.add(name)
            if member.isdir():
                continue
            require(member.isfile(), 'Linked or special archive member is forbidden')
            relative = '/'.join(path.parts[1:])
            if relative not in files:
                continue
            wanted = files[relative]
            require(member.size == wanted['bytes'], 'Locked member byte count differs: ' + relative)
            target = destination.joinpath(*path.parts[1:])
            require(target.is_relative_to(destination), 'Archive target escaped the runtime root')
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as source, target.open('xb') as output:
                count = 0
                while True:
                    block = source.read(1048576)
                    if not block:
                        break
                    count += len(block)
                    require(count <= wanted['bytes'], 'Member exceeded the declared byte count')
                    output.write(block)
            require(pin(target) == wanted, 'Locked member content differs: ' + relative)
            captured[relative] = wanted
    require(set(captured) == set(files), 'Missing locked runtime/reference member')
    return captured


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--edition', choices=['2.1', '2.3.4'], required=True)
    parser.add_argument('--academic-noncommercial', action='store_true')
    parser.add_argument('--archive', type=Path, help='Existing exact archive; omit for explicit generation-pinned download.')
    parser.add_argument('--reference', action='append', default=[], help='Locked tables/ member to retain; repeat for multiple references.')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--lock', type=Path, default=DEFAULT_LOCK)
    args = parser.parse_args(argv)
    root = args.out.absolute()
    created = False
    try:
        require(root.parent.is_dir() and root.parent.resolve() == root.parent, 'Require an existing canonical output parent')
        root.mkdir()
        created = True
        (root / 'WARNINGS.md').write_text('# BOLT-LMM preparation warnings and required actions\n\n**Check exit status and READY.json before use.**\n\n' + ACTION + '\n', encoding='utf8', newline='\n')
        lock = load_lock(args.lock.resolve())
        row = lock['editions'][args.edition]
        if args.edition == '2.1' and not args.academic_noncommercial:
            raise Unavailable('The unmodified historical2.1 prebuilt requires explicit --academic-noncommercial; sourceGPLv3 does not replace binary terms')
        if platform.system() != 'Linux' or platform.machine().lower() not in ('x86_64', 'amd64'):
            raise Unavailable('Original BOLT-LMM binary requires permitted Linux x86_64; no local WSL creation or implicit algorithm fallback')
        refs = set(args.reference)
        require(len(refs) == len(args.reference) and refs <= set(row['reference_files']), 'Unknown/duplicate reference request')
        specification = lock['archives'][row['archive_key']]
        archive = args.archive.resolve() if args.archive else root / 'distribution.tar.gz'
        if args.archive and not archive.is_file():
            raise Unavailable('Provide the exact local archive or omit --archive to allow its explicit download')
        if not args.archive:
            fetch(specification, archive)
        runtime = root / 'runtime'
        runtime.mkdir()
        selected = dict(row['runtime_files'], **{name: row['reference_files'][name] for name in sorted(refs)})
        identities = extract(archive, specification, selected, runtime)
        executable = runtime / 'bolt'
        executable.chmod(0o700)
        if (runtime / 'lib/libiomp5.so').exists():
            (runtime / 'lib/libiomp5.so').chmod(0o600)
        env = dict(os.environ)
        for key in ['LD_PRELOAD', 'LD_LIBRARY_PATH', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS']:
            env.pop(key, None)
        env.update(LC_ALL='C', LANG='C', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
        try:
            with (root / 'help.stdout.txt').open('xb') as stdout, (root / 'help.stderr.txt').open('xb') as stderr:
                result = subprocess.run([str(executable), '--helpFull'], cwd=runtime, env=env, stdout=stdout, stderr=stderr, timeout=60)
        except (FileNotFoundError, PermissionError) as error:
            raise Unavailable('Permitted original executable/host loader unavailable; inspect the runtime and host prerequisites') from error
        write(root / 'HELP-PROCESS.json', dict(exit=result.returncode, system=platform.system(), release=platform.release(),
            architecture=platform.machine(), stdout=pin(root / 'help.stdout.txt'), stderr=pin(root / 'help.stderr.txt')))
        help_text = (root / 'help.stdout.txt').read_text(errors='strict') + (root / 'help.stderr.txt').read_text(errors='strict')
        if result.returncode == -4 or 'error while loading shared libraries' in help_text:
            raise Unavailable('Original runtime CPU/native-library prerequisite is unavailable; inspect the help traces and use a compatible permitted host')
        require(result.returncode == 0, 'Original help probe failed, exit=' + str(result.returncode) + '; inspect HELP-PROCESS.json and both help traces')
        require(correct_banner(help_text, args.edition) and '--lmmForceNonInf' in help_text, 'Original edition/full association options differ')
        for name, wanted in identities.items():
            require(pin(runtime / name) == wanted, 'Runtime/reference changed during help probe: ' + name)
        write(runtime / 'BUILD.json', dict(schema_version=1, profile=PROFILE, edition=args.edition,
            system='Linux', architecture='x86_64', archive=specification,
            runtime_files=row['runtime_files'], reference_files={name: row['reference_files'][name] for name in sorted(refs)},
            source_archive=lock['archives'][row['source_archive_key']], source_files=row['source_files'],
            academic_noncommercial_acknowledged=args.academic_noncommercial,
            original_files_modified=False, fingerprints_establish_authenticity=False,
            help_probe=dict(exit=result.returncode, stdout=pin(root / 'help.stdout.txt'), stderr=pin(root / 'help.stderr.txt')),
            association_executed=False, runtime_qualified=False, whole_goal_complete=False))
        write(root / 'READY.json', dict(schema_version=1, status='EXACT_UNMODIFIED_BOLT_LMM_RUNTIME_PREPARED',
            profile=PROFILE, edition=args.edition, runtime=str(executable), build=str(runtime / 'BUILD.json'),
            build_identity=pin(runtime / 'BUILD.json'), association_executed=False, runtime_qualified=False))
        print(json.dumps(dict(status='EXACT_UNMODIFIED_BOLT_LMM_RUNTIME_PREPARED', edition=args.edition, association_executed=False)))
        return 0
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
        message = ('SKIP3 ANALYSIS SKIPPED: ' if code == 3 else 'FAIL2 NO RUNTIME ADMITTED: ') + str(error)
        print(message + '\nREQUIRED ACTION: ' + ACTION, file=sys.stderr)
        if created:
            if (root / 'READY.json').exists():
                (root / 'READY.json').rename(root / 'READY-UNADMITTED.json')
            write(root / 'FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2', error=str(error), required_action=ACTION))
        return code


if __name__ == '__main__':
    sys.exit(main())
