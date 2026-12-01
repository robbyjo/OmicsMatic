#!/usr/bin/env python3
# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the exact existing nf-core private container provider on allowed Linux.

Use the unchanged original installer with frozen repository responses and exact
RPMs. Never invoke WSL, use sudo, change namespaces policy, select newer package
versions, modify system Python, or execute an omics analysis.
"""
import argparse
import base64
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import stat
import subprocess
import sys
import time
import traceback
import urllib.error
import urllib.request

HERE = Path(__file__).resolve().parent
LOCK_PIN = dict(bytes=8108, sha256='ea62ee9bcc3635d10f744fd780256e94ed78d737af766baa70b9d7596d7aecbd')
ACTION = ('Missing or forbidden exact prerequisites, download/install permission or required Linux namespaces: '
    'SKIP3/exit3; skip dependent nf-core analysis. On an allowed x86_64 Linux host, run --plan, '
    'separately supply rpm2cpio/cpio and basic system utilities, then use NEW canonical --home/--out paths '
    'and --cache with --allow-install; add --allow-download only where permitted or supply exact offline '
    '--archive-dir files. Existing homes are checked without installation. Never enable WSL or change host '
    'security settings to pass this check. Integrity, capacity, extraction or process failure: FAIL2/exit2; '
    'read WARNINGS.md, FAILURE.json, failure.stacktrace and process traces, correct the cause and retry NEW '
    'paths. Never refresh fingerprints or substitute versions. This prepares the350-entry original provider '
    'and probes namespaces/version only; exact pipeline images, image execution health, engine/source/reference '
    'setup and complete workflow qualification remain separate. No scientific result or catalog credit.')
HELPERS = ['bash', 'rpm2cpio', 'cpio', 'unshare', 'realpath', 'uname', 'sed', 'awk', 'grep', 'sort',
    'mv', 'ln', 'mkdir', 'rm', 'chmod', 'rmdir', 'head', 'tail', 'cat', 'cut', 'tr', 'cp', 'getopt', 'xargs']
OFFLINE_CURL = '''#!PYTHON
import hashlib,json,sys
from pathlib import Path
mapping=json.loads(Path(MAPPING).read_bytes())
url=sys.argv[-1]
if url not in mapping:
 print('FAIL2: original installer requested an unpinned URL: '+url,file=sys.stderr);sys.exit(2)
row=mapping[url];source=Path(row['file'])
with source.open('rb') as stream: raw=stream.read(row['bytes']+1)
if len(raw)!=row['bytes'] or hashlib.sha256(raw).hexdigest()!=row['sha256']:
 print('FAIL2: original installer input changed: '+url,file=sys.stderr);sys.exit(2)
sys.stdout.buffer.write(raw)
'''


class Unavailable(Exception):
    pass


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pin(path):
    require(path.is_file() and not path.is_symlink(), 'Nonregular or linked input: ' + str(path))
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + '\n')


def load():
    require(pin(HERE / 'LOCK.json') == LOCK_PIN, 'Frozen provider lock changed')
    lock = json.loads((HERE / 'LOCK.json').read_bytes())
    require(lock['schema_version'] == 1 and lock['profile'] == 'NFCORE_APPTAINER1551_EL8_RELOCATABLE_V1'
        and len(lock['dependencies']) == 22, 'Exact original provider scope differs')
    inv = HERE / 'runtime-inventory.json'
    if not inv.exists():
        inv = HERE.parent / 'nfcore-deseq126/runtime-inventory.json'
    require(pin(inv) == {k: lock['runtime_inventory'][k] for k in ['bytes', 'sha256']}, 'Frozen350-entry runtime inventory changed')
    inventory = json.loads(inv.read_bytes())
    require(len(inventory) == 350, 'Incomplete exact runtime inventory')
    fixture = HERE / lock['repository_snapshot']['name']
    require(pin(fixture) == {k: lock['repository_snapshot'][k] for k in ['bytes', 'sha256']}, 'Frozen repository snapshot changed')
    with gzip.open(fixture, 'rb') as stream:
        raw = stream.read(16000001)
    require(len(raw) <= 16000000, 'Repository snapshot exceeds complete-input capacity')
    metadata = json.loads(raw)
    require(len(metadata) == 9, 'All nine frozen repository endpoints required')
    for url, row in metadata.items():
        raw = base64.b64decode(row['base64'], validate=True)
        require(url.startswith('https://') and len(raw) == row['bytes'] and hashlib.sha256(raw).hexdigest() == row['sha256'], 'Repository snapshot integrity differs')
    artifacts = [lock['installer'], lock['archive'], *lock['dependencies']]
    require(len({r['url'] for r in artifacts}) == len({r['name'] for r in artifacts}) == 24, 'Duplicate pinned artifact')
    return lock, inventory, metadata


def plan(lock):
    helpers = {name: shutil.which(name, path='/usr/bin:/bin') for name in HELPERS}
    return dict(status='PLAN_ONLY_EXACT_NFCORE_CONTAINER_PROVIDER', profile=lock['profile'],
        system=platform.system(), architecture=platform.machine(), python=sys.version.split()[0], helpers=helpers,
        missing_helpers=[n for n, p in helpers.items() if p is None],
        suggested_system_prerequisites='Where permitted: apt-get install rpm2cpio cpio util-linux; ordinary coreutils, grep, sed, gawk and bash are also required.',
        download_bytes=sum(r['bytes'] for r in [lock['installer'], lock['archive'], *lock['dependencies']]),
        exact_runtime_entries=350, exact_runtime_regular_file_bytes=163798052, minimum_free_bytes=536870912,
        scientific_analysis_executed=False, image_health_executed=False, required_action=ACTION)


def canonical(path):
    require(path is not None and path.is_absolute() and path == Path(os.path.normpath(path)), 'Supply normalized absolute paths')
    if not re.fullmatch(r'/[A-Za-z0-9_./-]+', str(path)):
        raise Unavailable('Original installer requires source-compatible ASCII paths; no renaming is performed')
    for parent in [path, *path.parents]:
        require(not parent.is_symlink(), 'Linked path component: ' + str(parent))
    return path


def disjoint(paths):
    for i, left in enumerate(paths):
        for right in paths[i + 1:]:
            require(not left.is_relative_to(right) and not right.is_relative_to(left), 'Home/report/cache/archive paths must be disjoint')


def inventory_of(home):
    require(home.is_dir() and not home.is_symlink(), 'Exact runtime home is not a regular directory')
    result = {}
    for path in sorted(home.rglob('*')):
        name = path.relative_to(home).as_posix()
        if path.is_symlink():
            require(path.resolve(strict=True).is_relative_to(home.resolve(strict=True)), 'Runtime link escapes exact home')
            result[name] = dict(kind='symlink', target=os.readlink(path))
        elif path.is_dir():
            result[name] = dict(kind='directory', mode=stat.S_IMODE(path.stat().st_mode))
        else:
            require(path.is_file(), 'Nonregular runtime member')
            mode = stat.S_IMODE(path.stat().st_mode)
            require(not mode & 0o6000, 'Privileged runtime helper refused')
            result[name] = dict(kind='file', mode=mode, **pin(path))
    return result


def artifact(row, cache, archive, allow_download):
    expected = {k: row[k] for k in ['bytes', 'sha256']}
    if archive:
        for name in [row['name'], row['sha256']]:
            candidate = archive / name
            if candidate.exists() or candidate.is_symlink():
                require(pin(candidate) == expected, 'Offline artifact differs: ' + str(candidate))
                return candidate
    cached = cache / row['sha256']
    if cached.exists() or cached.is_symlink():
        require(pin(cached) == expected, 'Cached artifact differs: ' + str(cached))
        return cached
    if not allow_download:
        raise Unavailable('Missing exact offline artifact; download not allowed: ' + row['name'])
    partial = cache / (row['sha256'] + '.part')
    require(not partial.exists() and not partial.is_symlink(), 'Preserved partial download exists; inspect it and use a NEW cache')
    request = urllib.request.Request(row['url'], headers={'User-Agent': 'OmicsMatic-nfcore-exact-provider'})
    try:
        with partial.open('xb') as target, urllib.request.urlopen(request, timeout=60) as response:
            require(response.status == 200, 'Unexpected exact-artifact HTTP status')
            size = 0
            while True:
                raw = response.read(min(1048576, row['bytes'] + 1 - size))
                if not raw:
                    break
                size += len(raw); require(size <= row['bytes'], 'Exact artifact exceeds locked length')
                target.write(raw)
    except (urllib.error.URLError, TimeoutError, PermissionError) as error:
        raise Unavailable('Exact artifact unavailable/forbidden; partial retained: ' + row['url']) from error
    require(pin(partial) == expected, 'Downloaded exact artifact integrity differs: ' + row['name'])
    os.replace(partial, cached)
    return cached


def process(command, out, label, env, timeout=600):
    record = dict(command=command, timeout_seconds=timeout, owned_process_group_only=True)
    started = time.monotonic()
    with (out / (label + '.stdout')).open('xb') as stdout, (out / (label + '.stderr')).open('xb') as stderr:
        child = subprocess.Popen(command, cwd=out, stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr,
            env=env, start_new_session=True, umask=0o022)
        record['pid'] = child.pid
        try:
            code = child.wait(timeout=timeout)
        except BaseException:
            try:
                os.killpg(child.pid, signal.SIGTERM)
                child.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL); child.wait(timeout=10)
            except ProcessLookupError:
                pass
            record.update(terminated_owned_group=True, exit_code=child.returncode, elapsed_seconds=time.monotonic() - started)
            write(out / (label + '.process.json'), record)
            raise
    record.update(exit_code=code, elapsed_seconds=time.monotonic() - started)
    write(out / (label + '.process.json'), record)
    require(all((out / (label + '.' + suffix)).stat().st_size <= 16777216 for suffix in ['stdout', 'stderr']), 'Process trace exceeds declared16MiB/member capacity')
    return code


def execute(args, lock, inventory, metadata):
    home, out = canonical(args.home), canonical(args.out)
    cache = canonical(args.cache) if args.cache else None
    archive = canonical(args.archive_dir) if args.archive_dir else None
    disjoint([p for p in [home, out, cache, archive] if p is not None])
    require(not out.exists() and out.parent.is_dir(), 'NEW report with an existing canonical parent required')
    out.mkdir(); report = plan(lock); write(out / 'PLAN.json', report)
    try:
        if platform.system() != 'Linux' or platform.machine() not in ['x86_64', 'amd64'] or sys.version_info < (3, 11):
            raise Unavailable('Original provider requires x86_64 Linux and Python3.11+; local WSL is never invoked')
        if report['missing_helpers']:
            raise Unavailable('Missing system prerequisites: ' + ', '.join(report['missing_helpers']))
        if not home.exists() and not args.allow_install:
            raise Unavailable('Exact runtime is missing and installation was not explicitly allowed')
        require(home.parent.is_dir(), 'Runtime parent must already exist')
        child_home = out / 'child-home'; child_home.mkdir()
        env = dict(PATH='/usr/bin:/bin', HOME=str(child_home), LANG='C.UTF-8', LC_ALL='C.UTF-8', TZ='UTC')
        ns = ['/usr/bin/unshare', '--user', '--map-root-user', '--mount', '--pid', '--fork', '/usr/bin/true']
        code = process(ns, out, 'namespace', env, timeout=30)
        if code:
            text = (out / 'namespace.stderr').read_text(errors='replace').lower()
            if 'not permitted' in text or 'permission denied' in text or 'not supported' in text or 'disabled' in text:
                raise Unavailable('Host forbids required unprivileged namespaces; no security setting was changed')
            raise ValueError('Namespace probe failed; inspect complete original process diagnostics')
        installed = False
        if not home.exists():
            if cache is None:
                raise Unavailable('New private installation requires an explicit disjoint --cache')
            require(cache.parent.is_dir(), 'Cache parent must exist')
            if not cache.exists(): cache.mkdir()
            require(cache.is_dir() and not cache.is_symlink(), 'Nonregular cache directory')
            if archive: require(archive.is_dir(), 'Offline archive directory missing')
            require(shutil.disk_usage(home.parent).free >= 536870912, 'Whole-provider disk capacity below512MiB; no subset is installed')
            artifacts = [lock['installer'], lock['archive'], *lock['dependencies']]
            paths = {r['url']: artifact(r, cache, archive, args.allow_download) for r in artifacts}
            runtime_inputs = {str(paths[r['url']]): {k: r[k] for k in ['bytes', 'sha256']} for r in artifacts}
            metadata_dir = out / 'repository'; metadata_dir.mkdir()
            mapping = {}
            for i, (url, row) in enumerate(metadata.items()):
                path = metadata_dir / str(i); path.write_bytes(base64.b64decode(row['base64'], validate=True))
                mapping[url] = dict(file=str(path), **{k: row[k] for k in ['bytes', 'sha256']})
            for row in lock['dependencies']:
                mapping[row['url']] = dict(file=str(paths[row['url']]), **{k: row[k] for k in ['bytes', 'sha256']})
            write(out / 'offline-curl-map.json', mapping)
            shim = out / 'bin'; shim.mkdir()
            script = OFFLINE_CURL.replace('PYTHON', sys.executable).replace('MAPPING', repr(str(out / 'offline-curl-map.json')))
            (shim / 'curl').write_text(script, encoding='utf8', newline='\n'); (shim / 'curl').chmod(0o755)
            env['PATH'] = str(shim) + ':/usr/bin:/bin'
            # The original -v parser recognizes local inputs by their .rpm
            # suffix. Preserve its literal artifact basename without copying it.
            selected_rpm = out / lock['archive']['name']
            selected_rpm.symlink_to(paths[lock['archive']['url']])
            command = ['/bin/bash', str(paths[lock['installer']['url']]), '-e', '-d', 'el8', '-v', str(selected_rpm), str(home)]
            require(process(command, out, 'original-installer', env) == 0, 'Original installer failed; retain all partial files and traces')
            require(all(pin(Path(n)) == p for n, p in runtime_inputs.items()), 'An original installer input changed')
            installed = True
        require(inventory_of(home) == inventory, 'Installed provider differs from complete frozen350-entry runtime inventory')
        require(process([str(home / 'bin/apptainer'), 'version'], out, 'version', env, timeout=30) == 0
            and (out / 'version.stdout').read_bytes() == lock['version_stdout'].encode(), 'Literal original version differs; no suffix is stripped')
        require(inventory_of(home) == inventory, 'Runtime changed during version probing')
        result = dict(status='PASS_EXACT_NFCORE_CONTAINER_RUNTIME_SETUP', profile=lock['profile'], home=str(home),
            installed=installed, complete_inventory_entries=350, inventory=lock['runtime_inventory'], literal_version=lock['version_stdout'],
            original_installer_modified=False, live_repository_resolution=False, host_security_settings_modified=False,
            system_python_modified=False, wsl_created_or_invoked=False, namespace_probe_passed=True,
            source_image_health_executed=False, scientific_analysis_executed=False, new_catalog_family_credit=0,
            whole_goal_complete=False, required_action=ACTION)
        (out / 'WARNINGS.md').write_text('# Exact nf-core container prerequisite only\n\n' + ACTION + '\n', encoding='utf8', newline='\n')
        write(out / 'COMPLETED.json', result)
        print(json.dumps(result)); return 0
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
        result = dict(status='SKIP3' if code == 3 else 'FAIL2', cause=str(error), required_action=ACTION,
            scientific_analysis_executed=False, new_catalog_family_credit=0, whole_goal_complete=False)
        write(out / 'FAILURE.json', result)
        (out / 'WARNINGS.md').write_text('# ' + result['status'] + '\n\n' + str(error) + '\n\n' + ACTION + '\n', encoding='utf8', newline='\n')
        (out / 'failure.stacktrace').write_text(traceback.format_exc(), encoding='utf8', newline='\n')
        print(json.dumps(result), file=sys.stderr); return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plan', action='store_true'); parser.add_argument('--home', type=Path); parser.add_argument('--out', type=Path)
    parser.add_argument('--cache', type=Path); parser.add_argument('--archive-dir', type=Path)
    parser.add_argument('--allow-install', action='store_true'); parser.add_argument('--allow-download', action='store_true')
    args = parser.parse_args()
    try:
        lock, inventory, metadata = load()
        if args.plan:
            print(json.dumps(plan(lock), indent=2)); return 0
        require(args.home and args.out, 'Supply --home and NEW --out, or --plan')
        return execute(args, lock, inventory, metadata)
    except Exception as error:
        code = 3 if isinstance(error, (Unavailable, PermissionError)) else 2
        print(('SKIP3: ' if code == 3 else 'FAIL2: ') + str(error) + '\n' + ACTION, file=sys.stderr); return code


if __name__ == '__main__':
    sys.exit(main())
