# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Execute and replay every original default profile on both complete control cohorts."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile
import hashlib
from prepare_runtime import HERE, command, pin, read, require, write
from preprocess import PROFILES, provider, verify


def validate(args):
    runtime = args.runtime.resolve(strict=True); provider(runtime)
    out = args.out.resolve(); require(not out.exists() and out.parent.is_dir(), 'NEW validation output required')
    out.mkdir(); (out / 'metadata').mkdir()
    if args.jar:
        command(out, 'producing-java-version', [shutil.which('java'), '-version'])
        with zipfile.ZipFile(args.jar) as jar:
            members = [name for name in jar.namelist() if name.startswith('org/jlinalg/') and
                ((Path(name).name.startswith('Minfi') and name.endswith('.class')) or name == 'org/jlinalg/cli/JLinAlgCli.class'
                 or name.startswith('org/jlinalg/omics/minfi140/')) and not name.endswith('/')]
            payloads = {name: dict(bytes=len(jar.read(name)), sha256=hashlib.sha256(jar.read(name)).hexdigest()) for name in sorted(members)}
        write(out / 'metadata/PRODUCING-JAR.json', dict(jar=pin(Path(args.jar)), entries=payloads,
            workflow_run=os.environ.get('GITHUB_RUN_ID'), workflow_source_commit=os.environ.get('GITHUB_SHA'),
            runtime_payload_or_jar_binary_exported=False))

    refs = read(HERE / 'REFERENCES.json')['files']; result = {}; failed = False
    for archive, count, label in [('minfiData_0.40.0.tar.gz', 6, '450k'), ('minfiDataEPIC_1.20.0.tar.gz', 3, 'EPIC')]:
        reference = refs[archive]; package = reference['package']; source = runtime / 'library' / package / 'extdata'
        all_idats = reference['original_IDAT_files']; expected = {}
        for item in all_idats:
            name = item['name'].split('/inst/extdata/', 1)[1]; original = source / name
            require(original.is_file() and original.stat().st_size == item['bytes'], 'Complete original IDAT missing')
            expected[name] = pin(original)
        actual = {p.relative_to(source).as_posix() for p in source.rglob('*.idat')}
        require(actual == set(expected), 'Unselected/missing control IDATs; never truncate cohort')
        basenames = sorted(name[:-9] for name in expected if name.endswith('_Grn.idat'))
        require(len(basenames) == count and len(all_idats) == 2 * count, 'Whole control cohort differs')
        sample_file = out / (label + '-samples.tsv')
        sample_file.write_text('sample_id\tbasename\n' + ''.join(Path(name).name + '\t' + name + '\n' for name in basenames), encoding='utf8', newline='\n')
        for profile in PROFILES:
            key = label + '-' + profile; item = dict(expected_samples=count, full_input_IDATs=expected, profile=profile, repetitions=[])
            result[key] = item
            try:
                for repetition in ['produce', 'replay']:
                    session = out / (key + '-' + repetition)
                    if args.jar:
                        if repetition == 'produce':
                            invocation = [shutil.which('java'), '-Xmx2g', '-cp', args.jar, 'org.jlinalg.cli.MinfiToolsCli',
                                '--runtime', str(runtime), '--idat-root', str(source), '--samples', str(sample_file),
                                '--profile', profile, '--python', sys.executable, '--out', str(session)]
                            if key == '450k-raw': invocation += ['--memory-gib','4','--cpus','1','--wall-seconds','1200','--workspace-gib','8','--file-gib','1']
                        else:
                            invocation = [shutil.which('java'), '-Xmx2g', '-cp', args.jar, 'org.jlinalg.cli.MinfiToolsCli',
                                '--replay-original', str(out / (key + '-produce')), '--runtime', str(runtime),
                                '--python', sys.executable, '--out', str(session)]
                        command(out, key + '-' + repetition, invocation, timeout=4100)
                        original_session = session / 'session'
                        completed = verify(original_session)
                        native = read(session / 'NATIVE-AUDIT.json')
                        for name in ['COMPLETED.json', 'NATIVE-AUDIT.json', 'request.json', 'process/process.json']:
                            shutil.copyfile(session / name, out / 'metadata' / (key + '-' + repetition + '-JAVA-' + name.replace('/', '--')))
                        shutil.copyfile(original_session / 'COMPLETED.json', out / 'metadata' / (key + '-' + repetition + '-ORIGINAL-CAPTURE.json'))
                        if repetition == 'produce':
                            command(out, key + '-portable-verify', [shutil.which('java'), '-Xmx2g', '-cp', args.jar,
                                'org.jlinalg.cli.MinfiToolsCli', '--verify', str(session)], timeout=600)
                    else:
                        command(out, key + '-' + repetition, [sys.executable, '-B', HERE / 'preprocess.py', '--runtime', runtime,
                            '--idat-root', source, '--samples', sample_file, '--profile', profile, '--out', session], timeout=3700)
                        original_session = session
                        completed = verify(original_session)
                        command(out, key + '-' + repetition + '-native', [shutil.which('java'), '-Xmx2g', '-cp', args.audit_classpath,
                            'org.jlinalg.omics.methylation.MinfiMatrixAudit', session], timeout=300)
                        native = read(out / ('metadata/' + key + '-' + repetition + '-native.stdout'))
                    for name, stats in native.get('per_assay', {}).items():
                        declared = read(original_session / 'assays' / name / 'MATRIX.json')
                        require(all(declared[field] == value for field, value in stats.items()), 'Original/native complete matrix dimension or marker-count mismatch')
                    item['repetitions'].append(dict(original=completed['original'], native=native,
                        complete_capture=pin(session / 'COMPLETED.json'), original_capture=pin(original_session / 'COMPLETED.json'),
                        complete_assay_files={name: identity for name, identity in completed['files'].items() if name.startswith('assays/')}))
                    # Original warnings/errors remain in full compact validation metadata.
                    if args.jar:
                        shutil.copyfile(session / 'WARNINGS.md', out / 'metadata' / (key + '-' + repetition + '-JAVA-WARNINGS.md'))
                    for name in ['ORIGINAL-WARNINGS.txt', 'WARNINGS.md', 'ORIGINAL-COMPLETED.json', 'SESSION.txt',
                                 'metadata/original-preprocessing.stdout', 'metadata/original-preprocessing.stderr']:
                        path = original_session / name
                        if path.exists(): shutil.copyfile(path, out / 'metadata' / (key + '-' + repetition + '-' + name.replace('/', '--')))
                require(item['repetitions'][0]['complete_assay_files'] == item['repetitions'][1]['complete_assay_files'],
                    'Fresh original normalization replay differs in complete axes/matrices/markers')
                item['status'] = 'PASS_FULL_COHORT_ORIGINAL_REPLAY_AND_NATIVE_COMPLETE_ASSAY_AUDIT'
            except Exception as error:
                failed = True; item['status'] = 'FAIL2'; item['error'] = str(error)
                for repetition in ['produce', 'replay']:
                    session = out / (key + '-' + repetition)
                    for prefix in ['', 'session/']:
                        for name in ['FAILURE.json', 'process/process.stderr', 'metadata/original-preprocessing.stdout', 'metadata/original-preprocessing.stderr']:
                            path = session / prefix / name
                            if path.exists(): shutil.copyfile(path, out / 'metadata' / (key + '-' + repetition + '-' + (prefix + name).replace('/', '--')))
            write(out / ('metadata/' + key + '-RESULT.json'), item)
    write(out / 'metadata/CONTROL-RESULTS.json', dict(status='FAIL2' if failed else 'PASS_ALL_COMPLETE_MINFI140_CONTROL_GRAPHS',
        controls=result, all_input_arrays_and_IDAT_addresses_selected=True, source_output_probe_counts_retained=True, independent_normalization_refit=False,
        author_cohort_or_paper_reproduced=False, whole_goal_complete=False))
    require(not failed, 'One or more original profiles failed; no whole family or paper admitted. Inspect every original profile error and remedy.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime', type=Path, required=True); parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--audit-classpath'); parser.add_argument('--jar', type=lambda x: str(Path(x).resolve(strict=True))); args = parser.parse_args()
    require(bool(args.jar) != bool(args.audit_classpath), 'Choose actual --jar or --audit-classpath')
    try: validate(args)
    except Exception as error: print('FAIL2: ' + str(error), file=sys.stderr); sys.exit(2)
