"""Prepare an isolated original minfi1.40 runtime; never modify a host R library."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import uuid

HERE = Path(__file__).resolve().parent


class Unavailable(Exception):
    pass


def require(value, message):
    if not value: raise ValueError(message)


def read(path): return json.loads(path.read_bytes())


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(value, indent=2) + '\n')


def command(out, label, args, timeout=300):
    folder = out / 'metadata'; start = time.monotonic()
    print('START ' + label, flush=True)
    with (folder / (label + '.stdout')).open('xb') as stdout, (folder / (label + '.stderr')).open('xb') as stderr:
        result = subprocess.run([str(x) for x in args], stdout=stdout, stderr=stderr, stdin=subprocess.DEVNULL, timeout=timeout)
    record = dict(command=[str(x) for x in args], exit=result.returncode, seconds=time.monotonic() - start,
        stdout=pin(folder / (label + '.stdout')), stderr=pin(folder / (label + '.stderr')))
    write(folder / (label + '.json'), record)
    require(result.returncode == 0, label + ' failed; inspect full metadata command traces')
    print('PASS ' + label, flush=True)
    return record


def inspect_plan():
    docker = shutil.which('docker'); server = None
    if docker:
        result = subprocess.run([docker, 'version', '--format', '{{.Server.Version}}'], capture_output=True, text=True, timeout=30)
        if result.returncode == 0: server = result.stdout.strip()
    return dict(platform=sys.platform, docker=docker, docker_server_version=server,
        cpus=os.cpu_count(), free_bytes=shutil.disk_usage(HERE).free, downloads_or_installs_executed=False,
        local_WSL_created_or_enabled=False, host_R_libraries_modified=False, analysis_executed=False)


def download(url, target, expected):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'OmicsMatic-explicit-original-minfi140-setup'}), timeout=180) as response, target.open('xb') as stream:
        size = 0
        for raw in iter(lambda: response.read(4194304), b''):
            size += len(raw); require(size <= expected['bytes'], 'Complete source object exceeds locked size'); stream.write(raw)
    require(pin(target) == {k: expected[k] for k in ['bytes', 'sha256']}, 'Complete source archive differs from lock')


def prepare(args):
    plan = inspect_plan()
    if sys.platform != 'linux' or not plan['docker'] or not plan['docker_server_version']:
        raise Unavailable('Use an allowed Linux host with an existing permitted Docker daemon; keep local WSL disabled')
    if not args.allow_install or not args.allow_download: raise Unavailable('Separate preparation requires explicit --allow-install --allow-download')
    out = args.out.resolve(); require(not out.exists() and out.parent.is_dir(), 'NEW canonical owned output required')
    require(str(out) == str(args.out.absolute()) and not any(c in str(out) for c in ',:\n\r'), 'Canonical path without mount separators required')
    out.mkdir(); (out / 'metadata').mkdir(); write(out / 'metadata/RESOURCE-PLAN.json', plan)
    require(shutil.disk_usage(out).free >= 16 * 1024**3 and plan['cpus'] >= 2, 'Provision at least16GiB free disk and2 CPUs; never reduce the reference cohort')
    base = read(HERE / 'RUNTIME-BASE.json'); refs = read(HERE / 'REFERENCES.json'); gcs = read(HERE / 'REFERENCE-GCS.json')
    require(gcs['status'] == 'PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK'
        and set(gcs['files']) == set(refs['files']), 'Complete canonical GCS reference receipt required')
    for name, expected in refs['files'].items():
        require(all(gcs['files'][name][k] == expected[k] for k in ['bytes', 'sha256'])
            and gcs['files'][name]['full_generation_readback_verified'], 'GCS reference identity/readback differs')
    for folder in ['library', 'package-cache', 'source-cache', 'reference-cache']: (out / folder).mkdir()
    source = base['source_archive']; archive = out / 'source-cache/minfi_1.40.0.tar.gz'
    download(source['url'], archive, source)
    with tarfile.open(archive) as tar:
        raw = tar.extractfile('minfi/DESCRIPTION').read(65537); require(len(raw) <= 65536, 'Source DESCRIPTION capacity exceeded')
        (out / 'source-DESCRIPTION').write_bytes(raw)
    for name, expected in refs['files'].items():
        print('DOWNLOAD_COMPLETE_REFERENCE ' + name, flush=True)
        download(expected['source_url'], out / 'reference-cache' / name, expected)
    order = sorted(refs['files'], key=lambda n: (0 if 'manifest_' in n else 2 if n.startswith('minfiData') else 1, n))
    (out / 'reference-install-order.txt').write_text('\n'.join(order) + '\n', encoding='utf8', newline='\n')
    shutil.copyfile(HERE / 'prepare_runtime.R', out / 'prepare_runtime.R')
    docker = plan['docker']; command(out, 'pull-exact-legacy-image', [docker, 'pull', base['image']], timeout=1800)
    command(out, 'inspect-exact-legacy-image', [docker, 'image', 'inspect', base['image']])
    inspected = read(out / 'metadata/inspect-exact-legacy-image.stdout')
    require(len(inspected) == 1 and inspected[0]['Id'] == base['config']['digest']
        and inspected[0]['Architecture'] == 'amd64' and inspected[0]['Os'] == 'linux', 'Exact original image/config/platform differs')
    nonce = uuid.uuid4().hex; cid = out / 'container.cid'
    args_container = [docker, 'run', '--rm', '--pull=never', '--read-only', '--cpus=2', '--memory=12g', '--pids-limit=256',
        '--label', 'org.omicsmatic.minfi140.setup=' + nonce, '--cidfile', cid,
        '--user', str(os.getuid()) + ':' + str(os.getgid()), '--tmpfs', '/tmp:rw,exec,nosuid,nodev,size=2g',
        '--mount', 'type=bind,src=' + str(out) + ',dst=/work',
        '--env', 'R_LIBS_USER=/work/library', '--env', 'OMP_NUM_THREADS=1', '--env', 'OPENBLAS_NUM_THREADS=1',
        '--env', 'MKL_NUM_THREADS=1', '--env', 'TZ=UTC', '--entrypoint', '/usr/local/bin/Rscript', base['image'],
        '--vanilla', '/work/prepare_runtime.R', '/work', 'ALLOW_INSTALL_AND_DOWNLOAD']
    try: command(out, 'install-exact-legacy-packages', args_container, timeout=5400)
    finally:
        if cid.exists():
            owned = cid.read_text().strip(); require(re.fullmatch('[0-9a-f]{64}', owned), 'Invalid owned container ID; preserve for inspection')
            observed = subprocess.run([docker, 'inspect', owned], capture_output=True, text=True, timeout=30)
            if observed.returncode == 0:
                item = json.loads(observed.stdout)[0]
                require(item['Config']['Labels'].get('org.omicsmatic.minfi140.setup') == nonce, 'Container owner label differs; never stop it')
                if item['State']['Running']:
                    stopped = subprocess.run([docker, 'stop', '--time', '15', owned], capture_output=True, text=True, timeout=45)
                    require(stopped.returncode == 0, 'Own container stop failed; preserve indeterminate attempt')
            else: require('No such object' in observed.stderr or 'No such container' in observed.stderr, 'Container observation failed; state remains indeterminate')
    loaded = read(out / 'metadata/ORIGINAL-RUNTIME-LOAD.json')
    require(loaded['R'] == '4.1.3' and loaded['packages']['minfi']['version'] == '1.40.0', 'Original legacy namespace did not load')
    files = {}
    for path in sorted((out / 'library').rglob('*')):
        require(not path.is_symlink(), 'Unexpected package link requires explicit provider qualification')
        if path.is_file(): files[path.relative_to(out / 'library').as_posix()] = pin(path)
    write(out / 'metadata/LIBRARY-INVENTORY.json', files)
    write(out / 'RUNTIME-COMPLETED.json', dict(status='COMPLETE_PRIVATE_ORIGINAL_MINFI140_RUNTIME_SETUP_ONLY',
        image=base['image'], config=base['config'], original_R='4.1.3', original_minfi='1.40.0',
        library_files=len(files), library_bytes=sum(x['bytes'] for x in files.values()), library_inventory=pin(out / 'metadata/LIBRARY-INVENTORY.json'),
        references=pin(HERE / 'REFERENCES.json'), gcs_receipt=pin(HERE / 'REFERENCE-GCS.json'),
        host_R_libraries_modified=False, source_or_namespace_modified=False, scientific_analysis_executed=False, whole_goal_complete=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--plan', action='store_true')
    parser.add_argument('--out', type=Path); parser.add_argument('--allow-install', action='store_true'); parser.add_argument('--allow-download', action='store_true')
    args = parser.parse_args()
    try:
        if args.plan: print(json.dumps(inspect_plan(), indent=2))
        else:
            require(args.out is not None, '--out NEW_DIRECTORY required'); prepare(args)
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        print(('SKIP3: dependent analysis skipped. ' if code == 3 else 'FAIL2: no complete runtime/result admitted. ')
            + str(error) + '. Read metadata command traces and original R stderr. Supply exact permitted prerequisites or fix the named source/integrity/process/capacity cause using NEW paths. Never patch the namespace, switch editions or enable local WSL.', file=sys.stderr)
        if args.out is not None and (args.out / 'metadata').is_dir():
            write(args.out / 'metadata/FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2', error=str(error), analysis_admitted=False, whole_goal_complete=False))
        sys.exit(code)
