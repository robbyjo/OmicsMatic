"""Actual packaged setup, full original provider bytes and refusal controls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import zipfile


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def write(path, value):
    with path.open('x', encoding='utf8', newline='\n') as stream: stream.write(json.dumps(value, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['java', 'jar', 'build-dir', 'out']: parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args(); root = args.out.resolve(); root.mkdir()
    java, jar = args.java.resolve(), args.jar.resolve(); producer = pin(jar)
    records = []; commands = root / 'commands'; commands.mkdir()

    def invoke(label, command, expected):
        with (commands / (label + '.stdout')).open('xb') as stdout, (commands / (label + '.stderr')).open('xb') as stderr:
            result = subprocess.run([str(x) for x in command], stdout=stdout, stderr=stderr, stdin=subprocess.DEVNULL, timeout=1200)
        records.append(dict(label=label, command=[str(x) for x in command], exit=result.returncode,
            stdout=pin(commands / (label + '.stdout')), stderr=pin(commands / (label + '.stderr'))))
        assert result.returncode in expected, (label, result.returncode, expected)
        return result.returncode

    base = [java, '-cp', jar, 'org.jlinalg.cli.NfcoreContainerSetupCli']
    kit = root / 'exported'; invoke('export-actual-jar-kit', [*base, '--export-setup', kit], {0})
    marker = json.loads((kit / 'EXPORT-COMPLETED.json').read_bytes())
    assert marker['status'] == 'COMPLETE_EXACT_NFCORE_CONTAINER_SETUP_EXPORT' and not marker['runtime_installed']
    assert len(marker['files']) == 4 and all(pin(kit / n) == p for n, p in marker['files'].items())
    script = [sys.executable, '-B', kit / 'prepare_runtime.py']
    invoke('actual-exported-plan', [*script, '--plan'], {0})
    home, cache = root / 'runtime', root / 'cache'
    def prep(label, runtime, report, flags=(), chosen_cache=cache, expected={0}):
        code = invoke(label, [*script, '--home', runtime, '--out', report, '--cache', chosen_cache, *flags], expected)
        if code:
            assert not (report / 'COMPLETED.json').exists()
            if (report / 'FAILURE.json').exists(): assert json.loads((report / 'FAILURE.json').read_bytes())['status'] == ('SKIP3' if code == 3 else 'FAIL2')
        return code
    prep('no-implicit-install', home, root / 'no-install', expected={3})
    assert not home.exists() and not cache.exists()
    code = prep('complete-original-provider-install', home, root / 'install', ['--allow-install', '--allow-download'], expected={0, 3})
    if code == 3:
        failure = json.loads((root / 'install/FAILURE.json').read_bytes())
        write(root / 'SUMMARY.json', dict(status='SKIP3_EXACT_NFCORE_PROVIDER_UNAVAILABLE_ON_HOST', failure=failure,
            producer=producer, commands=records, scientific_analysis_executed=False, new_catalog_family_credit=0, whole_goal_complete=False))
        print(json.dumps(failure)); return 3
    installed = json.loads((root / 'install/COMPLETED.json').read_bytes())
    assert installed['installed'] and installed['complete_inventory_entries'] == 350
    assert installed['literal_version'] == '1.5.5-1\n' and not installed['live_repository_resolution']
    assert not installed['host_security_settings_modified'] and not installed['wsl_created_or_invoked']
    inventory = json.loads((kit / 'runtime-inventory.json').read_bytes())
    regular = {n: row for n, row in inventory.items() if row['kind'] == 'file'}
    assert sum(row['bytes'] for row in regular.values()) == 163798052
    sums = root / 'ORIGINAL-SHA256SUMS'
    sums.write_text(''.join(row['sha256'] + '  ' + str(home / n) + '\n' for n, row in regular.items()), encoding='utf8', newline='\n')
    invoke('independent-gnu-complete-original-file-hashes', ['/usr/bin/sha256sum', '--check', sums], {0})
    prep('existing-exact-home-no-install', home, root / 'recheck')
    assert not json.loads((root / 'recheck/COMPLETED.json').read_bytes())['installed']
    prep('no-implicit-download', root / 'uninstalled', root / 'no-download', ['--allow-install'], root / 'empty-cache', {3})
    assert not (root / 'uninstalled').exists()
    changed = home / 'UNDECLARED-CONTROL-FILE'; changed.write_bytes(b'control')
    prep('reject-extra-runtime-member', home, root / 'changed-runtime', expected={2})
    changed.unlink()  # Only this newly created test file; original runtime files are untouched.
    prep('restored-exact-home-check', home, root / 'restored')
    before = {n: pin(kit / n) for n in marker['files']}
    invoke('preserve-existing-kit', [*base, '--export-setup', kit], {2})
    assert all(pin(kit / n) == p for n, p in before.items())
    completed = pin(root / 'install/COMPLETED.json')
    invoke('preserve-existing-completed-report', [*script, '--home', home, '--out', root / 'install', '--cache', cache], {2})
    assert pin(root / 'install/COMPLETED.json') == completed
    class_root = args.build_dir.resolve() / 'classes/java/main'
    classes = {p.relative_to(class_root).as_posix(): pin(p) for p in (class_root / 'org/jlinalg/cli').glob('NfcoreContainerSetupCli*.class')}
    assert len(classes) == 2
    with zipfile.ZipFile(jar) as archive:
        assert {n for n in archive.namelist() if n.startswith('org/jlinalg/cli/NfcoreContainerSetupCli') and n.endswith('.class')} == set(classes)
        for n, p in classes.items():
            raw = archive.read(n); assert dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()) == p
    assert pin(jar) == producer
    summary = dict(status='PASS_ACTUAL_PACKAGED_EXACT_NFCORE_CONTAINER_PROVIDER_AND_REFUSALS',
        system=os.uname().sysname, kernel=os.uname().release, producer=producer, compiled_classes_matching_jar=classes,
        export_files=marker['files'], runtime_inventory_entries=350, original_regular_files=len(regular), original_regular_file_bytes=163798052,
        independent_all_original_file_hashes_checked_with_gnu_sha256sum=True, complete_installation=installed,
        commands=records, positive_commands=sum(r['exit'] == 0 for r in records), skip3_commands=sum(r['exit'] == 3 for r in records), fail2_commands=sum(r['exit'] == 2 for r in records),
        source_image_health_executed=False, scientific_analysis_executed=False, new_catalog_family_credit=0, whole_goal_complete=False)
    write(root / 'SUMMARY.json', summary); print(json.dumps({k: summary[k] for k in ['status', 'original_regular_files', 'positive_commands', 'skip3_commands', 'fail2_commands']})); return 0


if __name__ == '__main__':
    sys.exit(main())
