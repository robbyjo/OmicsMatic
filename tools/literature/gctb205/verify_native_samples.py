"""Collect or verify scoped original-operator/native-component qualification."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

ROOT=Path(__file__).resolve().parents[3]
FIXTURE='src/test/resources/org/jlinalg/gwas/gctb205-posterior/'
CODE=['src/main/java/org/jlinalg/gwas/GctbPosteriorSamples.java',
      'src/test/java/org/jlinalg/gwas/GctbPosteriorSamplesTest.java','examples/GctbPosteriorSamplesExample.java',
      'tools/literature/gctb205/reference_samples.py','tools/literature/gctb205/check_packaged_samples.py',
      'tools/literature/gctb205/verify_native_samples.py','tools/literature/gctb205/SOURCE-LOCK.json',
      'docs/gctb205-native-samples.md']+[FIXTURE+x for x in ['REFERENCE.json','cases.zip','.gitattributes']]
CLASSES=['org/jlinalg/gwas/GctbPosteriorSamples'+suffix+'.class'for suffix in ['', '$Limits','$Result','$Cursor']]
STATUS='QUALIFIED_NATIVE_ORIGINAL_GCTB205_SPARSE_SAMPLE_OPERATOR_ONLY'


def pin(path):
    with path.open('rb')as stream:return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def read(path):return json.loads(path.read_bytes())


def require(value,message):
    if not value:raise ValueError(message)


def verify(q):
    require(q['status']==STATUS and set(q['source_files'])==set(CODE),'Complete selected native scope/source closure required')
    require(q['source_files']=={n:pin(ROOT/n)for n in CODE},'Selected native/reference source changed')
    reference=read(ROOT/FIXTURE/'REFERENCE.json');lock=read(ROOT/'tools/literature/gctb205/SOURCE-LOCK.json')
    require(reference['original_archive']=={k:lock[k]for k in ['bytes','sha256']}
        and reference['generator']==pin(ROOT/'tools/literature/gctb205/reference_samples.py')
        and reference['fixture_archive']==pin(ROOT/FIXTURE/'cases.zip')
        and reference['whole_GCTB_model_executed']is False and reference['source_operator_body_modified']is False,
        'Actual complete unchanged sparse C++ reference and fixture identities required')
    require(reference['cases']==170 and reference['complete_sample_cells']==57570 and reference['stored_records']==22138,'Complete original reference population required')
    require(q['junit']==dict(tests=3,failures=0,errors=0,skipped=0),'All selected native controls required')
    require(q['counts']==dict(cases=170,complete_sample_cells=57570,stored_records=22138,statistic_values=11925,
        NaN_classifications=24,infinite_values=2,dense_last_zero_signs_unrecoverable=3),'Whole native/source arithmetic and disclosed exceptions required')
    require(set(q['actual_compiled_classes'])==set(CLASSES),'Complete actual native class closure required')
    example=q['packaged_example']
    require(example['status']=='PASS_ACTUAL_PRODUCING_JAR_DOCUMENTED_NATIVE_SAMPLE_EXAMPLE'
        and example['exit']==0 and example['complete_columns']==20 and example['statistics_compared']==100
        and example['producing_jar']==q['producing_jar'] and example['example_source']==q['source_files']['examples/GctbPosteriorSamplesExample.java']
        and example['upstream_model_executed']is False,'Actual producing-JAR complete documented example required')
    for key in ['whole_GCTB_model_qualified','dense_parameter_stream_qualified','original_chain_completion_proven',
                'SNP_column_or_LD_binding_proven','NaN_payload_bits_compared','sparse_omitted_dense_zero_signs_recovered',
                'biological_accuracy_validated','author_recipe_reproduced','whole_goal_complete']:
        require(q[key]is False,'Unsupported native qualification claim: '+key)
    require(q['new_family_credit']==q['new_primary_review_credit']==0
        and q['integrity_records_are_not_execution_authentication']is True,'Native component adds no catalog credit or execution authentication')
    return q['counts']


def collect(args):
    test=ET.parse(args.junit/'TEST-org.jlinalg.gwas.GctbPosteriorSamplesTest.xml').getroot()
    junit={key:int(test.attrib[key])for key in ['tests','failures','errors','skipped']}
    require({t.attrib['name']for t in test.findall('testcase')}=={
        'everyOriginalCppSampleAndPosteriorStatistic()','implicitZerosUnalignedBurninAndOriginalNonfiniteArithmetic()',
        'malformedFinalRecordsAndWholePopulationCapacityAreRefused()'},'Every selected source, nonfinite and refusal test required')
    classes={}
    with zipfile.ZipFile(args.jar)as z:
        for name in CLASSES:
            raw=z.read(name);require(raw==(args.classes/name).read_bytes()and raw[:4]==bytes.fromhex('cafebabe')
                and int.from_bytes(raw[6:8],'big')==61,'Actual producing Java17 class differs: '+name)
            classes[name]=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
    q=dict(status=STATUS,recorded_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        source_files={name:pin(ROOT/name)for name in CODE},producing_jar=pin(args.jar),actual_compiled_classes=classes,
        junit=junit,actual_junit_xml=pin(args.junit/'TEST-org.jlinalg.gwas.GctbPosteriorSamplesTest.xml'),
        packaged_example=read(args.example),counts=dict(cases=170,complete_sample_cells=57570,stored_records=22138,
            statistic_values=11925,NaN_classifications=24,infinite_values=2,dense_last_zero_signs_unrecoverable=3),
        whole_GCTB_model_qualified=False,dense_parameter_stream_qualified=False,original_chain_completion_proven=False,
        SNP_column_or_LD_binding_proven=False,NaN_payload_bits_compared=False,sparse_omitted_dense_zero_signs_recovered=False,
        biological_accuracy_validated=False,author_recipe_reproduced=False,whole_goal_complete=False,
        new_family_credit=0,new_primary_review_credit=0,integrity_records_are_not_execution_authentication=True)
    verify(q);require(not args.out.exists(),'NEW native qualification required')
    with args.out.open('x',encoding='utf8',newline='\n')as stream:stream.write(json.dumps(q,indent=2)+'\n')
    return q['counts']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--check',type=Path)
    for name in ['jar','classes','junit','example','out']:p.add_argument('--'+name,type=Path)
    a=p.parse_args()
    if a.check:value=verify(read(a.check))
    else:
        require(all(getattr(a,n)is not None for n in ['jar','classes','junit','example','out']),'Collect requires complete actual artifacts')
        value=collect(a)
    print(json.dumps(dict(status=STATUS,counts=value,new_family_credit=0)))
