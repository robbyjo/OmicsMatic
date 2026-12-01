"""Full original Hi-C controls on an allowed Linux host, with complete native audits.

This development harness explicitly prepares exact prerequisites before calling
the unchanged typed analysis adapter. It uses every read/reference byte from
the frozen software control. It does not reconstruct the human P228 experiment.
"""
import argparse
from collections import Counter
import copy
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import urllib.request
import zipfile

REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
CASES = ['hindiii-regression', 'arima-paper-settings']


class Unavailable(Exception):
    pass


def require(value, message):
    if not value: raise ValueError(message)


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def read(path): return json.loads(path.read_bytes())


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(value, indent=2, allow_nan=False) + '\n')


def command(root, label, args, expected=0, timeout=1800):
    folder = root / 'metadata/commands'; folder.mkdir(parents=True, exist_ok=True)
    record = dict(label=label, command=[str(x) for x in args], expected_exit=expected)
    started = time.monotonic()
    print('START ' + label, flush=True)
    with (folder / (label + '.stdout')).open('xb') as stdout, (folder / (label + '.stderr')).open('xb') as stderr:
        child = subprocess.Popen(record['command'], stdout=stdout, stderr=stderr, stdin=subprocess.DEVNULL, start_new_session=True)
        try: code = child.wait(timeout=timeout)
        except BaseException:
            try:
                os.killpg(child.pid, signal.SIGTERM); child.wait(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid, signal.SIGKILL); child.wait(timeout=30)
            except ProcessLookupError: pass
            record.update(exit=child.returncode, elapsed_seconds=time.monotonic() - started, terminated_owned_root_group=True)
            write(folder / (label + '.json'), record)
            raise
    record.update(exit=code, elapsed_seconds=time.monotonic() - started,
        stdout=pin(folder / (label + '.stdout')), stderr=pin(folder / (label + '.stderr')))
    write(folder / (label + '.json'), record)
    if code == 3 and expected != 3:
        raise Unavailable(label + ' skipped by its prerequisite gate; inspect complete source traces')
    require(code == expected, label + ' failed with exit' + str(code) + '; inspect complete metadata/commands traces and captured wrapper/engine failures')
    print('PASS ' + label, flush=True)
    return record


def base(root):
    state = read(root / 'SETUP-COMPLETED.json')
    require(pin(Path(state['jar'])) == state['producer'], 'Actual producing JAR changed')
    return state, [state['java'], '-Xmx2g', '-cp', state['jar']]


def setup(args, root):
    if sys.platform != 'linux' or not args.allow_install or not args.allow_download:
        raise Unavailable('Use allowed Linux with explicit --allow-install --allow-download for this preparation harness')
    require(not root.exists() and root.parent.is_dir(), 'NEW owned validation root required')
    root.mkdir(); (root / 'metadata').mkdir()
    lock = read(HERE / 'CONTROL-INPUTS.json'); mirror = read(HERE / 'REFERENCE-GCS.json')
    require(mirror['status'] == 'PASS_COMPLETE_CREATE_ONLY_GCS_REFERENCE_MIRROR_AND_EXACT_GENERATION_READBACK'
        and set(mirror['files']) == set(lock['files']) and all(row['full_generation_readback_verified'] for row in mirror['files'].values()), 'Verified canonical GCS reference bundle required')
    memory = {line.split(':', 1)[0]: int(line.split()[1]) * 1024 for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith(('MemTotal:', 'MemAvailable:'))}
    java, jar = args.java.resolve(), args.jar.resolve(); producer = pin(jar)
    plan = dict(system=os.uname().sysname, kernel=os.uname().release, logical_cpus=os.cpu_count(), memory=memory,
        available_disk_bytes=shutil.disk_usage(root).free, minimum_free_bytes=12 * 1024**3, full_original_images=14, image_bytes=2150473852,
        complete_reference_contigs=236, complete_reference_bases=11375394, original_library_pairs=500000,
        declared_samples=2, declared_technical_libraries=3, input_pairs_per_control=1500000,
        source_commit='fe4ac656317d24c37e81e7940a526ed9ea812f8e', nextflow='22.10.6',
        prerequisite_download_install_explicitly_allowed=True, host_security_settings_changed=False,
        scientific_analysis_executed=False, whole_goal_complete=False)
    write(root / 'metadata/RESOURCE-PLAN.json', plan)
    require(plan['available_disk_bytes'] >= 12 * 1024**3, 'Provision at least12GiB for this complete control and all exact prerequisites; observed free bytes=' + str(plan['available_disk_bytes']) + '; no input subset')
    require(memory['MemAvailable'] >= 11 * 1024**3 and os.cpu_count() >= 4, 'Full declared controls require4 CPUs and11GiB currently available memory; inspect complete RESOURCE-PLAN.json')
    prefix = [java, '-Xmx2g', '-cp', jar]
    kits = root / 'kits'; kits.mkdir(); prereq = root / 'prerequisites'; prereq.mkdir()
    for label, name, action in [
        ('container', 'org.jlinalg.cli.NfcoreContainerSetupCli', '--export-setup'),
        ('engine', 'org.jlinalg.cli.NfcoreEngineToolsCli', '--export-runtime-setup'),
        ('source', 'org.jlinalg.cli.NfcoreSourceToolsCli', '--export-source-setup'),
        ('images', 'org.jlinalg.cli.NfcoreHic210ToolsCli', '--export-image-setup')]:
        command(root, 'export-' + label, [*prefix, name, action, kits / label])
    command(root, 'container-prerequisite-plan', [sys.executable, '-B', kits / 'container/prepare_runtime.py', '--plan'])
    command(root, 'prepare-exact-container-provider', [sys.executable, '-B', kits / 'container/prepare_runtime.py',
        '--home', prereq / 'container', '--out', prereq / 'container-report', '--cache', prereq / 'container-cache', '--allow-install', '--allow-download'])
    command(root, 'prepare-exact-engine', [sys.executable, '-B', kits / 'engine/install_nextflow.py', '--profile', 'linux-x86_64-nextflow-22.10.6',
        '--home', prereq / 'engine', '--report', prereq / 'engine-report', '--cache', prereq / 'engine-cache', '--allow-install', '--allow-download'])
    command(root, 'prepare-exact-source', [sys.executable, '-B', kits / 'source/setup.py', '--profile', 'nf-core/hic-2.1.0',
        '--home', prereq / 'source', '--report', prereq / 'source-report', '--cache', prereq / 'source-cache', '--allow-install', '--allow-download'])
    command(root, 'prepare-all-fourteen-images', [sys.executable, '-B', kits / 'images/setup.py', '--home', prereq / 'images',
        '--report', prereq / 'image-report', '--cache', prereq / 'image-cache', '--allow-install', '--allow-download'], timeout=3600)
    # Keep every installed image, then retire only the verified duplicate
    # download cache before the full graph allocates its own immutable capture.
    profile = read(REPO / 'src/main/resources/org/jlinalg/omics/nfcore-hic210/IMAGES.json')
    expected_cache = {row['pin']['sha256'] + '.sif': row['pin'] for row in profile['images'].values()}
    cache = prereq / 'image-cache'
    require(cache.resolve().is_relative_to(root) and not cache.is_symlink() and {p.name for p in cache.iterdir()} == set(expected_cache), 'Exact owned image-cache scope differs')
    for name, wanted in expected_cache.items():
        require(not (cache / name).is_symlink() and pin(cache / name) == pin(prereq / 'images' / name) == wanted, 'Image cache/replacement changed; retain both')
    before_free = shutil.disk_usage(root).free
    for name in expected_cache: (cache / name).unlink()
    cache.rmdir()
    write(root / 'metadata/CACHE-CLEANUP.json', dict(status='REMOVED_ONLY_VERIFIED_DUPLICATE_IMAGE_DOWNLOADS',
        path=str(cache), files=len(expected_cache), logical_bytes=sum(p['bytes'] for p in expected_cache.values()),
        measured_free_space_change_bytes=shutil.disk_usage(root).free - before_free,
        all_fourteen_installed_images_retained_and_verified=True, source_reference_or_cohort_subsets_created=False))
    refs = root / 'reference-inputs'; refs.mkdir()
    for name, expected in lock['files'].items():
        row = mirror['files'][name]
        require(all(row[k] == expected[k] for k in ['bytes', 'sha256']) and row['uri'] == lock['gcs_bundle_prefix'] + name, 'Canonical source/GCS identity differs')
        target = refs / name; target.parent.mkdir(parents=True, exist_ok=True)
        # Public immutable origin matches the fully verified private GCS copy.
        # No GCS credential is exported to the isolated CI runner.
        request = urllib.request.Request(expected['source_url'], headers={'User-Agent': 'OmicsMatic-complete-frozen-HiC-software-control'})
        with urllib.request.urlopen(request, timeout=120) as response, target.open('xb') as stream:
            size = 0
            while True:
                raw = response.read(1048576)
                if not raw: break
                size += len(raw); require(size <= expected['bytes'], 'Original reference exceeds locked complete length'); stream.write(raw)
        require(pin(target) == {k: expected[k] for k in ['bytes', 'sha256']}, 'Complete source reference differs from canonical GCS bytes')
    class_root = args.build_dir.resolve() / 'classes/java/main'
    classes = {p.relative_to(class_root).as_posix(): pin(p) for p in class_root.rglob('*.class')
        if p.name.startswith(('NfcoreHic210', 'HicProContactAudit', 'NfcoreContainerSet', 'NfcoreEngine', 'Nextflow'))}
    require('org/jlinalg/cli/NfcoreHic210ToolsCli.class' in classes and 'org/jlinalg/omics/contact/HicProContactAudit.class' in classes, 'Actual scientific classes absent')
    with zipfile.ZipFile(jar) as archive:
        for n, wanted in classes.items():
            raw = archive.read(n); require(dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()) == wanted, 'Compiled class differs from producing JAR: ' + n)
    require(pin(jar) == producer, 'JAR changed during prerequisite preparation')
    state = dict(status='COMPLETE_EXPLICIT_HIC_PREREQUISITES_AND_FROZEN_INPUTS', case=args.case, java=str(java), jar=str(jar), producer=producer,
        compiled_classes_matching_jar=classes, resource_plan=plan, control_input_lock=pin(HERE / 'CONTROL-INPUTS.json'),
        canonical_gcs_receipt=pin(HERE / 'REFERENCE-GCS.json'), source_profile=read(REPO / 'src/main/resources/org/jlinalg/omics/nfcore-hic210/SOURCE-PROFILE.json')['source_commit'],
        image_health_executed=False, scientific_analysis_executed=False, whole_goal_complete=False)
    write(root / 'SETUP-COMPLETED.json', state); write(root / 'metadata/SETUP-COMPLETED.json', state)


def execute_case(root, case):
    state, prefix = base(root); prereq = root / 'prerequisites'; refs = root / 'reference-inputs'
    require(case == state['case'], 'Case differs from the immutable setup declaration')
    request = read(REPO / 'examples/nfcore-hic210/request.json')
    pair = dict(fastq_1=str(refs / 'data/SRR4292758_00_R1.fastq.gz'), fastq_2=str(refs / 'data/SRR4292758_00_R2.fastq.gz'))
    # Original sample-sheet validation requires distinct first-mate paths for
    # technical libraries. Reuse the complete software control via literal,
    # checksum-verified copies; never relax the adapter's duplicate-path gate.
    duplicate = refs / 'technical-library-copy'; duplicate.mkdir()
    second_pair = {}
    copied = []
    for key, source in pair.items():
        original = Path(source); target = duplicate / original.name
        expected = pin(original); shutil.copyfile(original, target)
        require(pin(original) == pin(target) == expected, 'Complete technical-library copy changed')
        second_pair[key] = str(target)
        copied.append(dict(original=str(original), copy=str(target), **expected))
    write(root / 'metadata/TECHNICAL-LIBRARY-COPIES.json', dict(files=copied,
        complete_original_bytes_reused=True, biological_independence_claimed=False))
    request.update(source_directory=str(prereq / 'source/source'), container_home=str(prereq / 'container'), image_set=str(prereq / 'images/declaration.json'),
        fasta=str(refs / 'reference/W303_SGD_2015_JRIU00000000.fsa'), reference_assembly_label='Complete W303 SGD2015 JRIU00000000 upstream software-control snapshot bdf213; not GRCh38 or P228',
        samples=[dict(id='control_dup', libraries=[dict(pair), second_pair]), dict(id='control_single', libraries=[dict(pair)])],
        executor_cpus=4, executor_memory_bytes=8589934592, task_cpus=2, task_memory_bytes=4294967296, task_seconds=3600)
    request['limits'].update(wall_seconds=5400, cpu_seconds=21600, java_heap_mib=2048, java_cpus=4)
    if case == 'arima-paper-settings': request['science'].update(digestion='arima', tads_caller='hicexplorer', min_mapq=10)
    require(request['science']['hicpro_maps'] is False, 'Optional HiC-Pro maps remain outside this control scope')
    requests = root / 'requests'; requests.mkdir(exist_ok=True); path = requests / (case + '.json'); write(path, request)
    sessions = root / 'sessions'; sessions.mkdir(exist_ok=True); session = sessions / case
    command(root, 'execute-' + case, [*prefix, 'org.jlinalg.cli.NfcoreHic210ToolsCli', '--request', path,
        '--home', prereq / 'engine', '--setup-report', prereq / 'engine-report', '--out', session], timeout=5700)
    latest = read(session / 'latest.json'); require(latest['status'] == 'COMPLETED', 'No whole-wrapper completion')
    attempt = session / 'attempts' / latest['attempt']; audit = read(attempt / 'audit.json'); science = audit['scientific']
    require((science['reference_contigs'], science['reference_bases']) == (236, 11375394), 'Complete original FASTA geometry differs')
    require({r['sample']: r['input_read_pairs'] for r in science['samples']} == dict(control_dup=1000000, control_single=500000), 'Complete biological/technical library population differs')
    require(all(r['unique_input_read_ids'] == 500000 for r in science['samples']) and sum(m['bins'] for r in science['samples'] for m in r['matrices']) == 34636, 'Read or complete matrix-bin population differs')
    if case == 'hindiii-regression':
        require(all((r['source_valid_pairs'], r['source_cis_pairs'], r['source_trans_pairs']) == (29418, 9011, 20407) for r in science['samples']), 'Complete previous original-source regression differs')
    engine_latest = read(session / 'engine/latest.json'); trace = session / 'engine/attempts' / engine_latest['attempt'] / 'trace.tsv'
    with trace.open(encoding='utf8', newline='') as stream: tasks = list(csv.DictReader(stream, delimiter='\t'))
    require(tasks and all(row['status'] == 'COMPLETED' and row['exit'] == '0' for row in tasks), 'Complete selected original graph has unfinished/failed tasks')
    command(root, 'native-verify-' + case, [*prefix, 'org.jlinalg.cli.NfcoreHic210ToolsCli', '--verify', session], timeout=1800)
    result = dict(case=case, status='PASS_COMPLETE_ORIGINAL_GRAPH_AND_NATIVE_SOURCE_OUTPUT_CONTRACTS', request=request,
        original_tasks=len(tasks), trace_statuses=dict(Counter(r['status'] for r in tasks)), trace=pin(trace), audit=audit,
        completion=read(attempt / 'COMPLETED.json'), complete_input_pairs=1500000,
        deliberately_reused_software_control_libraries=True, independent_biological_replicates_claimed=False,
        whole_paper_reproduced=False, independent_all_fit_numerical_parity_claimed=False)
    write(root / 'metadata' / (case + '.json'), result)


def verify_without_originals(root):
    state, prefix = base(root)
    case = state['case']; require(case in CASES and (root / 'metadata' / (case + '.json')).is_file(), 'The complete declared original control is required')
    # All original commands are terminal before moving only our own prerequisites.
    for name in ['prerequisites', 'reference-inputs']:
        source, held = root / name, root / (name + '-held')
        require(source.is_dir() and not source.is_symlink() and source.resolve().is_relative_to(root) and not held.exists(), 'Owned original-path isolation guard failed')
        source.rename(held)
    command(root, 'native-verify-without-originals-' + case,
        [*prefix, 'org.jlinalg.cli.NfcoreHic210ToolsCli', '--verify', root / 'sessions' / case], timeout=1800)
    require(pin(Path(state['jar'])) == state['producer'], 'Producing JAR changed')
    result = read(root / 'metadata' / (case + '.json'))
    write(root / 'metadata/SUMMARY.json', dict(status='PASS_COMPLETE_ORIGINAL_HIC_GRAPH_AND_NATIVE_REPLAY_WITHOUT_ORIGINAL_PATHS',
        setup=state, case=result, full_original_graphs=1, complete_input_pairs=1500000,
        original_runtime_engine_source_and_reference_paths_absent_during_final_verification=True,
        actual_host='Linux', windows_execution_claimed=False, new_catalog_family_credit=0, new_source_reviews=0, whole_goal_complete=False))


def collect_diagnostics(root):
    destination = root / 'metadata/diagnostics'; destination.mkdir(parents=True, exist_ok=True)
    index = []
    for session in (root / 'sessions').glob('*') if (root / 'sessions').exists() else []:
        for pattern in ['latest.json', 'attempts/*/FAILURE.json', 'attempts/*/failure.stacktrace', 'attempts/*/report.json',
            'attempts/*/WARNINGS.md', 'engine/latest.json', 'engine/attempts/*/trace.tsv', 'engine/attempts/*/FAILURE.json',
            'engine/attempts/*/process.json', 'engine/attempts/*/process.stderr']:
            for path in session.glob(pattern):
                if path.is_file():
                    row = dict(case=session.name, member=str(path.relative_to(session)), **pin(path), complete_copy=path.stat().st_size <= 4194304)
                    index.append(row)
                    if not row['complete_copy']: continue
                    target = destination / session.name / path.relative_to(session); target.parent.mkdir(parents=True, exist_ok=True)
                    if not target.exists(): shutil.copyfile(path, target)
    write(destination / 'INDEX.json', dict(files=index, diagnostic_file_bytes_capacity=4194304,
        source_result_populations_truncated=False, oversized_diagnostics_not_copied_are_explicitly_indexed=True))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase', choices=['setup', *CASES, 'verify-without-originals', 'collect-diagnostics'], required=True)
    parser.add_argument('--case', choices=CASES)
    parser.add_argument('--out', type=Path, required=True); parser.add_argument('--java', type=Path); parser.add_argument('--jar', type=Path)
    parser.add_argument('--build-dir', type=Path); parser.add_argument('--allow-install', action='store_true'); parser.add_argument('--allow-download', action='store_true')
    args = parser.parse_args(); root = args.out.resolve()
    try:
        if args.phase == 'setup':
            require(args.java and args.jar and args.build_dir and args.case, 'Setup requires exact actual JAR, Java, case and build directory'); setup(args, root)
        elif args.phase in CASES: execute_case(root, args.phase)
        elif args.phase == 'verify-without-originals': verify_without_originals(root)
        else: collect_diagnostics(root)
    except Exception as error:
        code = 3 if isinstance(error, Unavailable) else 2
        print(('SKIP3: ANALYSIS SKIPPED. ' if code == 3 else 'FAIL2: NO COMPLETE RESULT ADMITTED. ')
            + str(error) + '. Preserve the original attempt and exact inputs; inspect metadata and source traces. Resolve the named prerequisite, integrity/process/numerical/capacity cause using NEW paths. Never reduce data or silently disable branches.', file=sys.stderr)
        if (root / 'metadata').is_dir():
            write(root / 'metadata' / ('FAILURE-' + args.phase + '.json'), dict(status='SKIP3' if code == 3 else 'FAIL2',cause=str(error),phase=args.phase,scientific_result_admitted=False,whole_goal_complete=False))
        sys.exit(code)
