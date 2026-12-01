"""Record actual native scran tests and the exact built adapter sources."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]


def pin(path):
    with path.open('rb') as source:
        return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(source,'sha256').hexdigest())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['test-results','jar','out']:
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    results={};totals=dict(tests=0,failures=0,errors=0,skipped=0)
    for name,count in [('cli.ScranWorkflowTest',12),('cli.ScranAuditTest',9),
                       ('singlecell.ScranHvgSelectionTest',7),('singlecell.ScranHvgOriginalTest',1)]:
        name='org.jlinalg.'+name;path=args.test_results/('TEST-'+name+'.xml')
        tree=ET.fromstring(path.read_bytes());counts={key:int(tree.attrib[key]) for key in totals}
        assert tree.attrib['name']==name and counts==dict(tests=count,failures=0,errors=0,skipped=0)
        assert len(tree.findall('testcase'))==count
        if name.endswith('ScranHvgOriginalTest'):
            assert 'SCRAN_ORIGINAL_HVG_CASES 2112 FULL_INPUT_ROWS 155520 SELECTED_ROWS 26209' in ''.join(tree.itertext())
        for key,value in counts.items():totals[key]+=value
        results[name]=dict(identity=pin(path),counts=counts,testcase_names=[node.attrib['name'] for node in tree.findall('testcase')])
    sources=list((ROOT/'src/main/java/org/jlinalg/cli').glob('Scran*.java'))
    sources+=[path for path in (ROOT/'src/main/resources/org/jlinalg/omics/scran').iterdir() if path.is_file()]
    sources+=[ROOT/name for name in [
        'src/main/java/org/jlinalg/singlecell/ScranHvgSelection.java',
        'src/test/java/org/jlinalg/cli/ScranWorkflowTest.java',
        'src/test/java/org/jlinalg/cli/ScranAuditTest.java',
        'src/test/java/org/jlinalg/singlecell/ScranHvgSelectionTest.java',
        'src/test/java/org/jlinalg/singlecell/ScranHvgOriginalTest.java',
        'src/test/resources/org/jlinalg/singlecell/scran/hvg-original.bin',
        'tools/literature/scran/GenericDefinitionTest.R',
        'tools/literature/scran/WholeWorkflowControls.R',
        'tools/literature/scran/workflow_controls.py',
        'tools/literature/scran/record_editions_tests.py',
        '.github/workflows/scran-workflow-validation.yml',
        '.github/workflows/scran-editions-validation.yml']]
    report=dict(schema_version=1,status='PASS_ACTUAL_NATIVE_SCRAN_EDITION_TESTS_RUNTIME_QUALIFICATION_SEPARATE',
        platform=platform.platform(),java_version=subprocess.check_output(['java','-version'],stderr=subprocess.STDOUT,text=True),
        tests=totals,results=results,actual_packaged_jar=pin(args.jar),
        files={str(path.relative_to(ROOT)).replace('\\','/'):pin(path) for path in sorted(set(sources))},
        editions=['1.28.2','1.30.2','1.34.0'],original_runtime_qualification_performed=False,
        catalog_credit=0,whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n') as out:
        out.write(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(status=report['status'],tests=totals,scientific_files=len(report['files']))))


if __name__=='__main__':
    main()
