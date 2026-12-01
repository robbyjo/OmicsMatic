"""Exercise the standalone native capture entry point from the producing JAR."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / 'src/test/resources/org/jlinalg/workflow/eager-capture'
MAIN = 'org.jlinalg.cli.NfcoreEagerCaptureAuditCli'


def check(java, jar, output):
    output.mkdir(parents=True, exist_ok=False)
    command = [str(java), '-Xmx512m', '-cp', str(jar), MAIN]
    help_result = subprocess.run(command + ['--help'], capture_output=True, text=True, timeout=60)
    assert help_result.returncode == 0 and 'SKIP3' in help_result.stdout and 'FAIL2' in help_result.stdout
    request = dict(schema_version=1, reference=str(FIXTURE / 'inputs/fasta.fasta'),
                   samples=[dict(id=sample, vcf=str(FIXTURE / f'genotyping/{sample}.unifiedgenotyper.vcf.gz'),
                                 original_bcftools_stats=str(FIXTURE / f'bcftools/stats/{sample}.vcf.stats'))
                            for sample in ['JK2782', 'JK2802', 'QC_VARIANT']],
                   maximum_file_bytes=100_000_000,
                   limits=dict(maximum_reference_bases=1_000_000, maximum_rows_per_sample=1_000_000,
                               maximum_stats_lines=1_000_000, maximum_samples=100,
                               maximum_line_characters=1_000_000, maximum_header_lines=10_000))
    expected = json.loads((FIXTURE / 'EXPECTED.json').read_text())
    outcomes = []
    for name, code in [('whole-original-cohort', 0), ('missing-original-input', 3), ('invalid-request', 2)]:
        case = output / name
        document = copy.deepcopy(request)
        if code == 3:
            document['reference'] = str(output / 'missing.fa')
        elif code == 2:
            document = {}
        request_path = output / (name + '.json')
        request_path.write_text(json.dumps(document), encoding='utf8')
        result = subprocess.run(command + ['--request', str(request_path), '--out', str(case)],
                                capture_output=True, text=True, timeout=180)
        (output / (name + '.stdout.txt')).write_text(result.stdout, encoding='utf8')
        (output / (name + '.stderr.txt')).write_text(result.stderr, encoding='utf8')
        assert result.returncode == code, (name, result.returncode, result.stderr)
        assert not (case / 'COMPLETED.json').exists()
        assert (case / 'WARNINGS.md').is_file()
        if code == 0:
            assert (case / 'COMPONENT_COMPLETED.json').is_file()
            audit = json.loads((case / 'audit.json').read_text())
            assert audit['reference_bases'] == 16770 and audit['reference_contigs'] == 1
            assert len(audit['samples']) == 3
            for sample in audit['samples']:
                wanted = expected['samples'][sample['id']]
                for key, value in wanted.items():
                    assert sample[key] == value, (sample['id'], key)
            for key in ['original_runtime_executed', 'full_eager_workflow_admitted', 'biological_result_admitted']:
                assert audit[key] is False
            assert audit['new_tool_credit'] == 0
        else:
            assert not (case / 'COMPONENT_COMPLETED.json').exists()
            assert 'REQUIRED ACTION' in result.stderr
            assert json.loads((case / 'FAILURE.json').read_text())['status'] == ('SKIP3' if code == 3 else 'FAIL2')
        outcomes.append(dict(case=name, expected_exit=code, actual_exit=result.returncode))
    with jar.open('rb') as stream:
        jar_pin = dict(bytes=jar.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())
    summary = dict(status='PASS_PACKAGED_NATIVE_CAPTURE_COMPONENT', checks=4, outcomes=outcomes,
                   producing_jar=jar_pin, complete_original_rows=50310,
                   original_runtime_executed=False, full_eager_workflow_admitted=False, new_tool_credit=0)
    (output / 'SUMMARY.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf8')
    print(json.dumps(summary))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java', type=Path, required=True)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    check(args.java.resolve(strict=True), args.jar.resolve(strict=True), args.out.resolve())
