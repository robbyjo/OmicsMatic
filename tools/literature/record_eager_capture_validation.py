"""Record the bounded Windows capture component qualification after real checks."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[2]


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def record(build, packaged):
    summary = json.loads((packaged / 'SUMMARY.json').read_text())
    jar = build / 'cli/omicsmatic-0.4.1.jar'
    assert pin(jar) == summary['producing_jar']
    expected = {'org.jlinalg.cli.NfcoreEagerCaptureVcfTest': 19,
                'org.jlinalg.cli.NfcoreEagerReadFilterTest': 2,
                'org.jlinalg.cli.NfcoreEagerScreeningReadsTest': 2}
    tests = []
    for name, count in expected.items():
        suite = ET.parse(build / f'test-results/test/TEST-{name}.xml').getroot()
        assert int(suite.attrib['tests']) == count and int(suite.attrib['failures']) == int(suite.attrib['errors']) == 0
        assert all('skipped' not in [child.tag for child in case] for case in suite.findall('testcase'))
        tests.append(dict(name=name, tests=count, failures=0, errors=0))
    classes = list((build / 'classes/java/main').rglob('*.class'))
    with zipfile.ZipFile(jar) as archive:
        for path in classes:
            assert archive.read(path.relative_to(build / 'classes/java/main').as_posix()) == path.read_bytes()
    sources = ['src/main/java/org/jlinalg/workflow/NfcoreEagerCaptureVcf.java',
               'src/main/java/org/jlinalg/cli/NfcoreEagerCaptureAuditCli.java',
               'src/test/java/org/jlinalg/cli/NfcoreEagerCaptureVcfTest.java',
               'tools/literature/eager_capture_reference.py', 'tools/literature/eager_capture_package.py',
               'tools/literature/record_eager_capture_validation.py', 'docs/eager-capture-audit-development.md']
    sources += [p.relative_to(ROOT).as_posix() for p in
                (ROOT / 'src/test/resources/org/jlinalg/workflow/eager-capture').rglob('*') if p.is_file()]
    qualification = dict(schema_version=1, status='PASS_WINDOWS_NATIVE_EAGER_CAPTURE_SELECTED_DATA_CONTRACTS',
                         platform=platform.platform(), java='Eclipse Temurin 21.0.4+7', gradle='9.7.1',
                         tests=tests, total_tests=23, packaged=summary, compiled_main_classes_matched_jar=len(classes),
                         source_files={name: pin(ROOT / name) for name in sorted(sources)},
                         independent_reference=dict(rows=50310, samples=3, original_file_pins=9, synthetic_reads=16696),
                         original_execution_repeated=False, licensed_program_included=False,
                         full_eager_workflow_admitted=False, linux_component_qualified=False,
                         biological_result_admitted=False, new_tool_credit=0,
                         catalog=dict(papers=250, scoped_families=203, native=37, upstream=166,
                                      reviewed_uses=2079, pending_uses=665, whole_goal_complete=False),
                         corrected_development_failure='Initial compilation refused a missing exception serialVersionUID under -Werror; fixed and all final checks rerun.',
                         warnings=['Selected complete diploid SNP/all-reference output profile only.',
                                   'No UG likelihood model, runtime authentication, complete EAGER workflow or author/biological equivalence.',
                                   'Missing input or unsupported profile: SKIP3/exit3; skip dependent assessment and supply exact permitted inputs.',
                                   'Invalid data, integrity, capacity or interruption: FAIL2/exit2; diagnose before a new output.',
                                   'Preserve original no-calls and AD=0 with positive DP.'])
    target = ROOT / 'docs/literature/eager-capture-validation'
    target.mkdir(exist_ok=True)
    (target / '.gitattributes').write_text('* -text whitespace=cr-at-eol\n', encoding='utf8', newline='\n')
    (target / 'QUALIFICATION.json').write_text(json.dumps(qualification, indent=2) + '\n', encoding='utf8', newline='\n')
    print(json.dumps(dict(status=qualification['status'], tests=23, packaged_checks=4,
                          main_classes_matched=len(classes), source_files=len(sources))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--packaged', type=Path, required=True)
    args = parser.parse_args()
    record(args.build.resolve(), args.packaged.resolve())
