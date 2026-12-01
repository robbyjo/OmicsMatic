"""Test packaged capture interfaces without installing or executing licensed tools."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import eager_capture_package as native

MAIN = 'org.jlinalg.cli.NfcoreEagerCaptureControlCli'


def checks(java, jar, output):
    output.mkdir(parents=True, exist_ok=False)
    native.check(java, jar, output / 'native-complete-cohort')
    command = [str(java), '-Xmx512m', '-cp', str(jar), MAIN]
    help_result = subprocess.run(command + ['--help'], capture_output=True, text=True, timeout=60)
    assert help_result.returncode == 0 and 'not yet qualified' in help_result.stdout and 'out of GitHub' in help_result.stdout
    limits = dict(maximum_reference_bases=1_000_000, maximum_rows_per_sample=1_000_000,
                  maximum_stats_lines=1_000_000, maximum_samples=100,
                  maximum_line_characters=1_000_000, maximum_header_lines=10_000, maximum_design_rows=10_000)
    request = dict(schema_version=1, executor_cpus=4, executor_memory_bytes=17179869184,
                   accepted_academic_noncommercial_terms=True, audit_limits=limits)
    for key in ['engine_recipe', 'image_set', 'private_provider', 'container_home', 'nextflow_home', 'setup_report']:
        request[key] = str(output / ('missing-' + key))
    outcomes = [dict(case='help', expected_exit=0, actual_exit=0)]
    for name, document, code in [('missing-runtime', request, 3),
                                  ('unaccepted-terms', dict(request, accepted_academic_noncommercial_terms=False), 3),
                                  ('invalid-request', {}, 2)]:
        source = output / (name + '.json')
        source.write_text(json.dumps(document), encoding='utf8')
        destination = output / name
        result = subprocess.run(command + ['--request', str(source), '--out', str(destination)],
                                capture_output=True, text=True, timeout=120)
        assert result.returncode == code, (name, result.returncode, result.stderr)
        assert 'REQUIRED ACTION' in result.stderr and 'not yet qualified' in result.stderr
        assert (destination / 'WARNINGS.md').is_file()
        assert not (destination / 'COMPLETED.json').exists() and not (destination / 'CONTROL_COMPLETED.json').exists()
        assert json.loads((destination / 'FAILURE.json').read_text())['status'] == ('SKIP3' if code == 3 else 'FAIL2')
        if name == 'unaccepted-terms':
            assert 'terms were not explicitly accepted' in result.stderr
        outcomes.append(dict(case=name, expected_exit=code, actual_exit=result.returncode))
    destination = output / 'missing-runtime'
    before = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in destination.iterdir() if p.is_file()}
    repeated = subprocess.run(command + ['--request', str(output / 'missing-runtime.json'), '--out', str(destination)],
                              capture_output=True, text=True, timeout=60)
    assert repeated.returncode == 2
    assert before == {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in destination.iterdir() if p.is_file()}
    outcomes.append(dict(case='existing-output-preserved', expected_exit=2, actual_exit=2))
    saved = subprocess.run(command + ['--verify', str(destination)], capture_output=True, text=True, timeout=60)
    assert saved.returncode == 2 and 'Failed private capture control' in saved.stderr
    outcomes.append(dict(case='saved-failure-rejected', expected_exit=2, actual_exit=2))
    native_summary = json.loads((output / 'native-complete-cohort/SUMMARY.json').read_text())
    result = dict(status='PASS_PACKAGED_CAPTURE_NATIVE_DATA_AND_CONTROL_REFUSALS', checks=10,
                  native_checks=native_summary, control_checks=outcomes,
                  original_runtime_executed=False, new_controller_positive_execution_qualified=False,
                  private_program_included=False, new_tool_credit=0)
    (output / 'SUMMARY.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf8', newline='\n')
    print(json.dumps(dict(status=result['status'], checks=10, producing_jar=native_summary['producing_jar'])))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', type=Path, required=True)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    checks(args.java.resolve(strict=True), args.jar.resolve(strict=True), args.out.resolve())
