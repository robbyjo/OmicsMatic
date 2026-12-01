"""Verify scoped original-provider preparation evidence without installing software."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
Q = 'docs/literature/nfcore-container-setup-validation/QUALIFICATION.json'
EXPECTED = {**{n: 0 for n in ['export-actual-jar-kit', 'actual-exported-plan', 'complete-original-provider-install',
    'independent-gnu-complete-original-file-hashes', 'existing-exact-home-no-install', 'restored-exact-home-check']},
    **{n: 3 for n in ['no-implicit-install', 'no-implicit-download']},
    **{n: 2 for n in ['reject-extra-runtime-member', 'preserve-existing-kit', 'preserve-existing-completed-report']}}


def require(value, message):
    if not value: raise ValueError(message)


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def verify(root):
    q = json.loads((root / Q).read_bytes())
    require(q['status'] == 'QUALIFIED_EXACT_NFCORE_CONTAINER_PROVIDER_ON_OBSERVED_UBUNTU22_WITH_WINDOWS_EXPORT', 'Scoped qualification status differs')
    require(q['producing_source_commit'] == '80bb31ab7151d013bb312cb48df8abd8e519a333', 'Exact producing source commit differs')
    require(all(pin(root / n) == p for n, p in q['source_files'].items()), 'Qualified source, original inventory or fixture changed')
    verifier = q['receipt_verifier']; require(verifier['path'] == 'tools/literature/nfcore_container/verify_qualification.py'
        and pin(root / verifier['path']) == {k: verifier[k] for k in ['bytes', 'sha256']}, 'Receipt verifier changed')
    require(q['new_catalog_family_credit'] == q['new_source_reviews'] == 0 and q['whole_goal_complete'] is False
        and q['source_image_health_executed'] is False and q['scientific_analysis_executed'] is False
        and q['whole_nfcore_family_qualified'] is False, 'Preparation earned unsupported analysis or catalog credit')
    ci = q['github_ci']; require(ci['run'] == 46743149114 and ci['overall_conclusion'] == 'failure'
        and [(j['id'], j['name'], j['conclusion']) for j in ci['jobs']] == [
        (142985486813, 'original (ubuntu-22.04)', 'success'), (142985487529, 'original (ubuntu-24.04)', 'failure')],
        'Preserve the actual successful and skipped/failing CI outcomes')
    for host in ['ubuntu-22.04', 'ubuntu-24.04']:
        value = ci['hosts'][host]
        require(value['python_tests']['tests'] == 12 and value['python_tests']['failures'] == value['python_tests']['errors'] == value['python_tests']['skipped'] == 0,
            'All12 source/input/refusal tests required on each host')
        require(value['java_tests'] == dict(tests=2, failures=0, errors=0, skipped=0), 'Both Java export/no-overwrite tests required')
    success = ci['hosts']['ubuntu-22.04']['packaged']
    require(success['status'] == 'PASS_ACTUAL_PACKAGED_EXACT_NFCORE_CONTAINER_PROVIDER_AND_REFUSALS'
        and success['runtime_inventory_entries'] == 350 and success['original_regular_files'] == 281
        and success['original_regular_file_bytes'] == 163798052
        and success['independent_all_original_file_hashes_checked_with_gnu_sha256sum'], 'Complete original provider byte identity required')
    require({r['label']: r['exit'] for r in success['commands']} == EXPECTED and len(success['commands']) == 11
        and (success['positive_commands'], success['skip3_commands'], success['fail2_commands']) == (6, 2, 3), 'Every actual packaged setup/refusal control required')
    require(len(success['compiled_classes_matching_jar']) == 2 and len(success['export_files']) == 4, 'Actual complete producing JAR/export identity required')
    installed = success['complete_installation']
    require(installed['literal_version'] == '1.5.5-1\n' and installed['complete_inventory_entries'] == 350
        and installed['installed'] and installed['namespace_probe_passed'] and not installed['live_repository_resolution']
        and not installed['original_installer_modified'] and not installed['host_security_settings_modified']
        and not installed['system_python_modified'] and not installed['wsl_created_or_invoked'], 'Literal unchanged provider and permitted host operations required')
    skipped = ci['hosts']['ubuntu-24.04']['packaged']
    require(skipped['status'] == 'SKIP3_EXACT_NFCORE_PROVIDER_UNAVAILABLE_ON_HOST' and skipped['failure']['status'] == 'SKIP3'
        and 'Host forbids required unprivileged namespaces' in skipped['failure']['cause']
        and 'Operation not permitted' in ci['hosts']['ubuntu-24.04']['namespace_stderr'], 'Real Ubuntu24 namespace restriction must remain prominent')
    require(q['windows_export']['java_tests'] == dict(tests=2, failures=0, errors=0, skipped=0)
        and q['windows_export']['original_runtime_installed'] is False and len(q['windows_export']['compiled_classes']) == 2,
        'Portable Windows export is not Linux runtime execution')
    return dict(status=q['status'], original_inventory_entries=350, original_regular_files=281,
        ubuntu24_status='SKIP3_UNPRIVILEGED_NAMESPACE_MAPPING_FORBIDDEN', new_catalog_family_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--root', type=Path, default=ROOT); args = parser.parse_args()
    print(json.dumps(verify(args.root.resolve()), indent=2))
