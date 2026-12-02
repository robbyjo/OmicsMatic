# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Run complete original minfi1.40 default preprocessing on explicitly paired IDATs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import uuid
from prepare_runtime import HERE, PROVIDER_PROFILE, Unavailable, command, inspect_plan, library_inventory, pin, read, require, write

PROFILES = ('raw', 'noob', 'illumina', 'quantile', 'funnorm', 'noob-quantile')
ACTION = ('SKIP3: supply the exact separately prepared allowed Linux Docker runtime and paired IDAT inputs; dependent analysis is skipped. '
          'FAIL2: no complete result for source, data, integrity, process, numerical or capacity errors. Read FAILURE.json and metadata/original-preprocessing.stderr; '
          'correct the named cause using NEW output paths. Never alter upstream methods, reduce samples/probes or enable local WSL.')


def regular(path):
    require(path.is_file() and not path.is_symlink(), 'Regular non-link file required: ' + str(path))


def inventory(root):
    result = {}
    for path in sorted(root.rglob('*')):
        require(not path.is_symlink(), 'Symlink is outside this provider: ' + str(path))
        if path.is_file(): result[path.relative_to(root).as_posix()] = pin(path)
    return result


def provider(runtime):
    if not (runtime / 'RUNTIME-COMPLETED.json').exists():
        raise Unavailable('Exact completed private minfi1.40 provider is missing; complete permitted separate preparation')
    regular(runtime / 'RUNTIME-COMPLETED.json')
    completed = read(runtime / 'RUNTIME-COMPLETED.json')
    require(completed['status'] == 'COMPLETE_PRIVATE_ORIGINAL_MINFI140_RUNTIME_SETUP_ONLY', 'Completed exact provider required')
    if completed.get('provider_profile') != PROVIDER_PROFILE:
        raise Unavailable('Current full preprocessing requires the explicit preprocessCore1.56 supported serial build; separately prepare a NEW permitted runtime, retaining the prior threaded failure')
    base = read(HERE / 'RUNTIME-BASE.json')
    require(completed['preprocessCore_serial_source'] == base['serial_dependency'] and completed['preprocessCore_serial_binary'] == pin(runtime / 'library/preprocessCore/libs/preprocessCore.so')
        and completed['preprocessCore_serial_symbol_audit'] == pin(runtime / 'metadata/verify-preprocessCore-supported-serial-symbols.stdout'), 'Exact supported serial dependency source/binary/symbol evidence differs')
    require(completed['image'] == base['image'] and completed['config'] == base['config'], 'Exact original image differs')
    for field, name in [('references', 'REFERENCES.json'), ('gcs_receipt', 'REFERENCE-GCS.json')]:
        require(completed[field] == pin(HERE / name), 'Canonical complete reference identity differs')
    require(completed['library_inventory'] == pin(runtime / 'metadata/LIBRARY-INVENTORY.json'), 'Library inventory changed')
    require(library_inventory(runtime) == read(runtime / 'metadata/LIBRARY-INVENTORY.json'), 'Complete installed runtime changed')
    return completed


def verify(out):
    regular(out / 'COMPLETED.json'); completed = read(out / 'COMPLETED.json')
    require(completed['status'] == 'COMPLETE_ORIGINAL_MINFI140_PREPROCESSING', 'No complete result admitted')
    expected = completed['files']
    actual = inventory(out); actual.pop('COMPLETED.json')
    require(actual == expected, 'Complete captured input/source/output fingerprints changed')
    require(completed['original']['input_samples'] == completed['original']['output_samples'], 'Source dropped samples')
    return completed


def run(args):
    plan = inspect_plan()
    require(1 <= args.cpus <= 256 and 1 <= args.memory_gib <= 1024 and 1 <= args.wall_seconds <= 604000, 'Explicit whole-cohort CPU/memory/time capacities out of range')
    if sys.platform != 'linux' or not plan['docker'] or not plan['docker_server_version']:
        raise Unavailable('Original execution requires an existing allowed Linux Docker daemon; --verify is portable')
    if plan['available_memory_bytes'] is None: raise Unavailable('Native Linux MemAvailable capacity observation is required')
    require(args.cpus <= plan['cpus'] and (args.memory_gib + 1) * 1024**3 <= plan['available_memory_bytes'],
        'Insufficient currently available whole-cohort CPU/RAM for the declared limits plus1GiB host reserve; provision capacity or choose feasible explicit limits, never reduce input arrays')
    if args.runtime is None or args.samples is None or args.idat_root is None:
        raise Unavailable('--runtime, --samples and --idat-root must be supplied explicitly')
    if not args.runtime.is_dir() or not args.idat_root.is_dir():
        raise Unavailable('Declared exact runtime or paired-IDAT input root is unavailable')
    runtime = args.runtime.resolve(strict=True); source_root = args.idat_root.resolve(strict=True)
    out = args.out.resolve()
    require(not out.exists() and out.parent.is_dir() and str(out) == str(args.out.absolute()), 'NEW canonical output required')
    for path in [runtime, source_root, out]: require(not any(c in str(path) for c in ',:\r\n'), 'Mount separator in path')
    require(not (out.is_relative_to(runtime) or runtime.is_relative_to(out) or out.is_relative_to(source_root) or source_root.is_relative_to(out)), 'Runtime, input root and owned output must be disjoint')
    require(shutil.disk_usage(out.parent).free >= 8 * 1024**3, 'At least8GiB free complete-cohort output capacity required')
    out.mkdir(mode=0o700); (out / 'metadata').mkdir()
    (out / 'PROFILE.txt').write_text(args.profile + '\n', encoding='ascii', newline='\n')
    completed = provider(runtime); write(out / 'metadata/PROVIDER.json', completed)
    write(out / 'metadata/RESOURCE-PLAN.json', plan)
    write(out / 'metadata/ANALYSIS-LIMITS.json', dict(cpus=args.cpus, memory_gib=args.memory_gib, wall_seconds=args.wall_seconds, pids=256, all_supplied_arrays_selected=True))
    regular(args.samples)
    with args.samples.open(encoding='utf8', newline='') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    require(rows and set(rows[0]) == {'sample_id', 'basename'}, 'Require nonempty sample_id/basename TSV')
    require(len({x['sample_id'] for x in rows}) == len(rows) and len({x['basename'] for x in rows}) == len(rows), 'Duplicate samples/basenames')
    (out / 'inputs').mkdir(); identities = {}
    with (out / 'samples.tsv').open('x', encoding='utf8', newline='\n') as stream:
        stream.write('sample_id\tbasename\n')
        for row in rows:
            sample = row['sample_id']; name = row['basename']
            require(re.fullmatch('[A-Za-z0-9][A-Za-z0-9_.-]{0,127}', sample) is not None, 'Literal safe sample ID required')
            rel = Path(name)
            require(not rel.is_absolute() and '..' not in rel.parts and name != '' and not any(c in name for c in '\t\r\n'), 'Relative literal paired-IDAT basename required')
            for color in ['Grn', 'Red']:
                source = source_root / (name + '_' + color + '.idat'); regular(source)
                require(source.resolve().is_relative_to(source_root), 'Input escapes declared root')
                before = pin(source); target = out / 'inputs' / (sample + '_' + color + '.idat')
                shutil.copyfile(source, target)
                require(before == pin(target) == pin(source), 'IDAT changed during full capture')
                identities[target.name] = dict(original=str(source), **before)
            stream.write(sample + '\t' + sample + '\n')
    write(out / 'metadata/INPUTS.json', identities)
    shutil.copyfile(HERE / 'preprocess.R', out / 'preprocess.R')
    base = read(HERE / 'RUNTIME-BASE.json'); docker = plan['docker']
    try: command(out, 'inspect-provider-image', [docker, 'image', 'inspect', base['image']])
    except ValueError:
        error = (out / 'metadata/inspect-provider-image.stderr').read_text(errors='replace')
        if 'No such image' in error or 'No such object' in error:
            raise Unavailable('Exact already-installed original Docker image missing; use separate allowed preparation or retain the skip') from None
        raise
    observed = read(out / 'metadata/inspect-provider-image.stdout')
    require(len(observed) == 1 and observed[0]['Id'] == base['config']['digest'], 'Exact existing provider image required')
    nonce = args.owner_token or uuid.uuid4().hex; cid = out / 'container.cid'
    require(re.fullmatch('[0-9a-f]{32}', nonce), 'Literal 32-hex owned analysis token required')
    write(out / 'metadata/CONTAINER-OWNER.json', dict(nonce=nonce, docker=str(docker), cid_file='container.cid'))
    command_line = [docker, 'run', '--rm', '--pull=never', '--network=none', '--read-only', '--cpus=' + str(args.cpus), '--memory=' + str(args.memory_gib) + 'g', '--pids-limit=256',
        '--label', 'org.omicsmatic.minfi140.analysis=' + nonce, '--cidfile', str(cid), '--user', str(os.getuid()) + ':' + str(os.getgid()),
        '--tmpfs', '/tmp:rw,nosuid,nodev,noexec,size=1g', '--mount', 'type=bind,src=' + str(runtime) + ',dst=/runtime,readonly',
        '--mount', 'type=bind,src=' + str(out) + ',dst=/work', '--env', 'R_LIBS_USER=/runtime/library',
        '--env', 'OMP_NUM_THREADS=1', '--env', 'OPENBLAS_NUM_THREADS=1', '--env', 'MKL_NUM_THREADS=1', '--env', 'TZ=UTC',
        '--entrypoint', '/usr/local/bin/Rscript', base['image'], '--vanilla', '/work/preprocess.R', '/work', args.profile]
    try: command(out, 'original-preprocessing', command_line, timeout=args.wall_seconds)
    finally:
        if cid.exists():
            owned = cid.read_text().strip(); require(re.fullmatch('[0-9a-f]{64}', owned), 'Invalid owned container ID')
            result = subprocess.run([docker, 'inspect', owned], capture_output=True, text=True, timeout=30)
            if result.returncode == 0:
                item = json.loads(result.stdout)[0]
                require(item['Config']['Labels'].get('org.omicsmatic.minfi140.analysis') == nonce, 'Owner label differs; never stop another container')
                if item['State']['Running']:
                    stop = subprocess.run([docker, 'stop', '--time', '15', owned], capture_output=True, text=True, timeout=45)
                    require(stop.returncode == 0, 'Own container stop failed; preserve indeterminate attempt')
            else: require('No such object' in result.stderr or 'No such container' in result.stderr, 'Container observation failed; preserve indeterminate attempt')
    original = read(out / 'ORIGINAL-COMPLETED.json')
    require(original['status'] == 'COMPLETE_ORIGINAL_MINFI140_PREPROCESSING' and original['profile'] == args.profile
        and original['input_samples'] == original['output_samples'] == len(rows), 'Original complete sample set differs')
    require(provider(runtime) == completed, 'Runtime changed during original computation')
    (out / 'WARNINGS.md').write_text('# Original minfi1.40 preprocessing\n\n' + ACTION + '\n\n'
        'This uses original defaults on the explicitly supplied cohort. It does not reproduce an author cohort, probe-exclusion recipe or independent normalization fit. '
        'Read ORIGINAL-WARNINGS.txt and metadata/original-preprocessing.stderr for every original warning. '
        'P185 literally reports low detection p values p<0.001; this worker does not silently reinterpret or apply that paper-specific filter.\n', encoding='utf8', newline='\n')
    write(out / 'COMPLETED.json', dict(schema_version=1, status=original['status'], original=original, profile=args.profile,
        files=inventory(out), host_libraries_modified=False, downloads_or_installs_executed=False, independent_normalization_refit=False,
        author_cohort_or_paper_reproduced=False, whole_goal_complete=False))
    verify(out)
    print('COMPLETE_ORIGINAL_MINFI140_PREPROCESSING ' + str(out))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime', type=Path); parser.add_argument('--samples', type=Path); parser.add_argument('--idat-root', type=Path)
    parser.add_argument('--memory-gib', type=int, default=6); parser.add_argument('--cpus', type=int, default=2)
    parser.add_argument('--wall-seconds', type=int, default=3600)
    parser.add_argument('--owner-token'); parser.add_argument('--profile', choices=PROFILES); parser.add_argument('--out', type=Path, required=True); parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if hasattr(signal, 'SIGTERM'):
        def interrupted(signum, frame): raise KeyboardInterrupt('Owned analysis interrupted; stop only its labeled container')
        signal.signal(signal.SIGTERM, interrupted)
    try:
        if args.verify: verify(args.out); print('PASS_PORTABLE_COMPLETE_CAPTURE_HASHES')
        else:
            if sys.version_info[:2] != (3, 12): raise Unavailable('Original controller requires explicitly selected Python3.12')
            require(args.profile is not None, '--profile required'); run(args)
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        print(('SKIP3' if code == 3 else 'FAIL2') + ': ' + str(error) + '. ' + ACTION, file=sys.stderr)
        if args.out.is_dir() and (args.out / 'metadata').is_dir() and not args.verify:
            write(args.out / 'FAILURE.json', dict(status='SKIP3' if code == 3 else 'FAIL2', error=str(error), required_action=ACTION, complete_result_admitted=False))
        sys.exit(code)
