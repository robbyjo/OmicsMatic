"""Record real public-command tests and the literal scientific-source inverse."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
import scran_dispatch_checkpoint as dispatch


def pin(path):
    with path.open('rb') as source:
        return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(source,'sha256').hexdigest())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['test-results','jar','scratch','out']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();args.scratch.mkdir()
    totals=dict(tests=0,failures=0,errors=0,skipped=0);results={}
    for name,count in [('cli.ScranDispatchTest',4),('cli.ScranWorkflowTest',12),('cli.ScranAuditTest',9),
                       ('singlecell.ScranHvgSelectionTest',7),('singlecell.ScranHvgOriginalTest',1)]:
        name='org.jlinalg.'+name;path=args.test_results/('TEST-'+name+'.xml');tree=ET.fromstring(path.read_bytes())
        actual={key:int(tree.attrib[key]) for key in totals}
        assert tree.attrib['name']==name and actual==dict(tests=count,failures=0,errors=0,skipped=0)
        assert len(tree.findall('testcase'))==count
        for key,value in actual.items():totals[key]+=value
        results[name]=dict(identity=pin(path),counts=actual,testcase_names=sorted(node.attrib['name'] for node in tree.findall('testcase')))
    scientific=json.loads((ROOT/dispatch.Q).read_bytes())
    view=dispatch.PriorRoot(ROOT)
    for name,expected in scientific['scientific_sources'].items():assert pin(view/name)==expected,name
    inverse=dispatch.compatibility(ROOT)
    java=Path(os.environ['JAVA_HOME'])/'bin'/('java.exe' if os.name=='nt' else 'java')
    def run(name,arguments,expected):
        folder=args.scratch/name;folder.mkdir();argv=[str(java),'-jar',str(args.jar),*arguments]
        with (folder/'stdout.txt').open('xb') as out,(folder/'stderr.txt').open('xb') as err:
            result=subprocess.run(argv,cwd=ROOT,stdout=out,stderr=err,stdin=subprocess.DEVNULL,timeout=120)
        assert result.returncode==expected,(name,result.returncode)
        return dict(exit_code=result.returncode,stdout=pin(folder/'stdout.txt'),stderr=pin(folder/'stderr.txt'))
    checks={};checks['help']=run('help',['scran-tools','--help'],0)
    help_text=(args.scratch/'help/stdout.txt').read_text();assert '1.28.2/1.30.2/1.34.0' in help_text and 'SKIP3/exit3' in help_text
    checks['discoverability']=run('discoverability',['--help'],0)
    assert 'scran-tools --help' in (args.scratch/'discoverability/stdout.txt').read_text()
    target=args.scratch/'exported-setup';checks['setup']=run('setup',['scran-tools','--export-setup',str(target)],0)
    manifest=json.loads((target/'SETUP-MANIFEST.json').read_bytes());assert len(manifest['files'])==18
    assert manifest['installation_performed'] is False and manifest['analysis_performed'] is False
    assert not(target/'COMPLETED.json').exists()
    for name,expected in manifest['files'].items():assert pin(target/name)==expected==pin(ROOT/'src/main/resources/org/jlinalg/omics/scran'/name)
    invalid=args.scratch/'invalid.json';invalid.write_text('{}',encoding='utf8')
    failed=args.scratch/'invalid-output';checks['invalid_request']=run('invalid-request',['scran-tools','--request',str(invalid),'--out',str(failed)],2)
    assert 'REQUIRED ACTION' in (args.scratch/'invalid-request/stderr.txt').read_text()
    assert json.loads((failed/'FAILURE.json').read_bytes())['status']=='FAIL2_NO_COMPLETE_SCRAN_RESULT'
    assert not(failed/'COMPLETED.json').exists()
    names=set(scientific['scientific_sources'])|{dispatch.CLI,
        'src/test/java/org/jlinalg/cli/ScranDispatchTest.java','tools/literature/scran_dispatch_checkpoint.py',
        'tools/literature/scran/record_dispatch_tests.py','.github/workflows/scran-dispatch-validation.yml',
        dispatch.BEFORE+'/CHECKPOINT.json',dispatch.BEFORE+'/.gitattributes',dispatch.Q}
    names.update(dispatch.BEFORE+'/'+name for name in dispatch.ORIGINALS.values())
    report=dict(schema_version=1,status='PASS_ACTUAL_SCRAN_PUBLIC_INTERFACE_TESTS_ONLY',platform=platform.platform(),
        java_version=subprocess.check_output([str(java),'-version'],stderr=subprocess.STDOUT,text=True),tests=totals,results=results,
        source_pins={name:pin(ROOT/name) for name in sorted(names)},actual_producing_jar=pin(args.jar),
        public_interface_inverse=inverse,packaged_checks=checks,exported_setup_assets=manifest['files'],
        historical_qualified_scientific_sources_unchanged=True,original_runtime_execution_repeated=False,
        scientific_analysis_performed=False,catalog_credit=0,whole_goal_complete=False)
    with args.out.open('x',encoding='utf8',newline='\n') as out:out.write(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(status=report['status'],tests=totals,packaged_checks=len(checks),scientific_sources_preserved=len(scientific['scientific_sources']))))


if __name__=='__main__':main()
