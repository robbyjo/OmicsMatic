"""Genuine original binary/Java prerequisite controls. No imputation credit."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def pin(path):
    raw = path.read_bytes()
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def read(path):
    return json.loads(path.read_bytes())


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n', encoding='utf8')


def main(args):
    root = args.out.resolve()
    root.mkdir()
    binding = args.binding.resolve(strict=True)
    runtime = binding.parent
    profile = read(runtime / 'PROFILES.json')['profiles'][args.edition]
    cases = []

    def java(label, selected=binding, edition=args.edition, mode='verify', expected=0):
        command = [str(args.java), '-cp', str(args.jar) + os.pathsep + str(args.probe_classes),
                   'org.jlinalg.cli.GlimpseRuntimeProbe', str(selected), edition, str(root / label), mode]
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
        (root / (label + '.stdout')).write_bytes(result.stdout)
        (root / (label + '.stderr')).write_bytes(result.stderr)
        assert result.returncode == expected, (label, result.returncode, result.stderr.decode(errors='replace'))
        if expected:
            assert not (root / label / 'COMPLETED.json').exists()
            proof = read(root / label / 'FAILURE.json')
            assert proof['status'] == ('SKIP3' if expected == 3 else 'FAIL2') and proof['complete_runtime'] is False
        else:
            proof = read(root / label / 'COMPLETED.json')
            assert proof['imputation_performed'] is False and proof['catalog_credit'] == 0
        cases.append(dict(case=label, exit_code=expected, result=proof))

    java('whole-original-help', mode='help')
    java('missing-runtime', selected=root / 'absent/runtime-binding.json', expected=3)
    java('unqualified-edition', edition='2.0.0', expected=3)

    def separate(label):
        destination = root / (label + '.runtime')
        command = [sys.executable, '-B', str(args.setup.resolve()), '--edition', args.edition,
                   '--out', str(destination), '--offline-files', str(runtime / 'bin')]
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
        assert result.returncode == 0, (label, result.stderr.decode(errors='replace'))
        (root / (label + '.setup.stdout')).write_bytes(result.stdout)
        return destination

    modified = separate('refreshed-forged-binding')
    row = profile['executables']['phase']
    executable = modified / 'bin' / row['file']
    executable.chmod(0o700)
    with executable.open('ab') as stream:
        stream.write(b'controlled corruption - never executed\n')
    executable.chmod(0o500)
    complete = read(modified / 'COMPLETED.json')
    complete['executables']['phase'].update(pin(executable))
    write(modified / 'COMPLETED.json', complete)
    forged = read(modified / 'runtime-binding.json')
    forged['executables']['phase'].update(pin(executable))
    forged['setup_completed'] = pin(modified / 'COMPLETED.json')
    write(modified / 'runtime-binding.json', forged)
    java('refreshed-hashes-cannot-replace-original', selected=modified / 'runtime-binding.json', expected=2)

    extra = separate('extra-file')
    (extra / 'not-in-original-runtime.txt').write_text('extra', encoding='utf8')
    java('whole-runtime-extra-member', selected=extra / 'runtime-binding.json', expected=2)

    mode = separate('changed-mode')
    (mode / 'bin').chmod(0o777)
    java('changed-directory-permissions', selected=mode / 'runtime-binding.json', expected=2)

    incomplete = separate('incomplete-setup')
    (incomplete / 'COMPLETED.json').unlink()
    java('incomplete-setup-is-unavailable', selected=incomplete / 'runtime-binding.json', expected=3)

    late = separate('late-runtime-change')
    java('late-runtime-population-change', selected=late / 'runtime-binding.json', mode='late-extra', expected=2)

    processes = []
    for path in sorted((root / 'whole-original-help').rglob('process.json')):
        process = read(path)
        assert process['owned_live_after_cleanup'] == []
        processes.append(dict(path=path.relative_to(root).as_posix(), exit_code=process['exit_code'],
                              owned_live_after_cleanup=[]))
    assert len(processes) == len(profile['executables']) + 1
    original_pins = {role: pin(runtime / 'bin' / row['file']) for role, row in profile['executables'].items()}
    assert all(original_pins[role] == {k: row[k] for k in ['bytes', 'sha256']}
               for role, row in profile['executables'].items())
    record = dict(schema_version=1, status='PASS_ORIGINAL_GLIMPSE_RUNTIME_CONTROLS_ONLY', edition=args.edition,
                  actual_producing_jar=pin(args.jar), cases=cases, original_binary_pins=original_pins,
                  owned_process_checks=processes, original_binaries_executed_unmodified=True,
                  corrupt_negative_copies_executed=False, imputation_performed=False,
                  full_cohort_adapter_qualified=False, catalog_credit=0, whole_goal_complete=False)
    write(root / 'COMPLETED.json', record)
    print(json.dumps(dict(status=record['status'], edition=args.edition, cases=len(cases),
                          original_diagnostic_commands=len(processes), catalog_credit=0)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['binding', 'out', 'setup', 'jar', 'java', 'probe-classes']:
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--edition', required=True)
    main(parser.parse_args())
