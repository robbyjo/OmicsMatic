"""Record actual complete Java test results and exact source/fixture identities."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
FILES=[
    'src/main/java/org/jlinalg/singlecell/ScranHvgSelection.java',
    'src/test/java/org/jlinalg/singlecell/ScranHvgSelectionTest.java',
    'src/test/java/org/jlinalg/singlecell/ScranHvgOriginalTest.java',
    'src/test/resources/org/jlinalg/singlecell/scran/hvg-original.bin',
    'tools/literature/scran/OriginalHvgSelection.R',
    'tools/literature/scran/hvg_reference.py',
    'tools/literature/scran/record_hvg_tests.py',
    '.github/workflows/scran-hvg-validation.yml',
]


def pin(p):
    raw=p.read_bytes()
    return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--test-results',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    source=json.loads((ROOT/'docs/literature/scran-hvg-validation/ORIGINAL-REFERENCE.json').read_bytes())
    assert source['status']=='PASS_THREE_UNCHANGED_ORIGINAL_SCRAN_HVG_REFERENCE_POPULATIONS'
    for path,key in [('tools/literature/scran/OriginalHvgSelection.R','generator'),
                     ('tools/literature/scran/hvg_reference.py','reference_utility')]:
        assert pin(ROOT/path)==source[key],path
    assert [x['edition'] for x in source['versions']]==['1.28.2','1.30.2','1.34.0']
    fixture=pin(ROOT/'src/test/resources/org/jlinalg/singlecell/scran/hvg-original.bin')
    for version in source['versions']:
        assert version['reference']==fixture and version['exit_code']==0
        assert version['counts']==dict(cases=2112,input_rows=155520,selected_rows=26209)
    rows={}; counts=dict(tests=0,failures=0,errors=0,skipped=0)
    for name,total in [('ScranHvgSelectionTest',7),('ScranHvgOriginalTest',1)]:
        file=a.test_results/('TEST-org.jlinalg.singlecell.'+name+'.xml')
        tree=ET.fromstring(file.read_bytes())
        actual={key:int(tree.attrib[key]) for key in counts}
        assert actual==dict(tests=total,failures=0,errors=0,skipped=0),(name,actual)
        assert len(tree.findall('testcase'))==total
        for key,value in actual.items(): counts[key]+=value
        rows[file.name]=dict(identity=pin(file),counts=actual,
            testcase_names=[node.attrib['name'] for node in tree.findall('testcase')])
        if name=='ScranHvgOriginalTest':
            assert 'SCRAN_ORIGINAL_HVG_CASES 2112 FULL_INPUT_ROWS 155520 SELECTED_ROWS 26209' in ''.join(tree.itertext())
    result=dict(schema_version=1,status='PASS_NATIVE_SCRAN_HVG_SELECTION_TESTS',
        platform=platform.platform(),java_version=subprocess.check_output(['java','-version'],stderr=subprocess.STDOUT,text=True),
        tests=counts,results=rows,files={n:pin(ROOT/n) for n in FILES},
        original_reference=pin(ROOT/'docs/literature/scran-hvg-validation/ORIGINAL-REFERENCE.json'),
        source_function_only=True,installed_scran_package_qualified=False,
        modelGeneVar_implemented=False,whole_scran_family_qualified=False,catalog_credit=0,whole_goal_complete=False)
    with a.out.open('x',encoding='utf8',newline='\n') as out:
        out.write(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],tests=counts,original_cases=2112)))


if __name__=='__main__':
    try:
        main()
    except Exception as error:
        print('FAIL2: Actual native scran selection tests or source/fixture identities differ: '+str(error),file=sys.stderr)
        sys.exit(2)
