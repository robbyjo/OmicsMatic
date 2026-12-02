"""Collect/check the bounded original R-eigen workflow qualification, without family admission."""
import argparse
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

ROOT=Path(__file__).resolve().parents[3]
FOLDER='docs/literature/gctb205-source-audit/'
CODE=['src/main/java/org/jlinalg/cli/'+n+'.java'for n in ['GctbToolsCli','GctbSourceNumbers','GctbWorkflowData','GctbWorkflowAudit','GctbWorkflowRuntime']]
CODE+=['src/test/java/org/jlinalg/cli/GctbWorkflowTest.java','src/main/java/org/jlinalg/gwas/GctbPosteriorSamples.java','docs/gctb-tools.md']
CODE+=['tools/literature/gctb205/'+n+'.py'for n in ['prepare_tutorial_controls','capture_libc_reference','mirror_derived_controls','check_workflow_corruptions','verify_workflow']]
CODE+=['src/main/resources/org/jlinalg/omics/gctb205/'+n for n in ['SOURCE-LOCK.json','README.md']]
RECORDS=['R-EIGEN-WORKFLOW-EXECUTIONS.json','R-EIGEN-LINUX-REFUSALS.json','R-EIGEN-WINDOWS-PORTABLE.json','R-EIGEN-NATIVE-CORRUPTION-REFUSALS.json','LIBC-NUMBER-REFERENCE.json','ORIGINAL-CONTROL-ATTEMPTS.json','TUTORIAL-PREPARED-INPUTS.json','TUTORIAL-LD-PREPARED.json','TUTORIAL-DERIVED-REFERENCE-LOCK.json','TUTORIAL-DERIVED-REFERENCE-GCS.json']
STATUS='QUALIFIED_ORIGINAL_GCTB205_SINGLE_THREAD_SINGLE_CHAIN_DEFAULT_PRIOR_SCALED_R_EIGEN_ONLY'


def pin(p):
    with p.open('rb')as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())


def read(p):return json.loads(p.read_bytes())


def verify(q):
    assert q['status']==STATUS and q['source_files']=={n:pin(ROOT/n)for n in CODE}
    assert q['records']=={n:pin(ROOT/FOLDER/n)for n in RECORDS}
    x=read(ROOT/FOLDER/'R-EIGEN-WORKFLOW-EXECUTIONS.json');producer=x['producer'];assert q['producer']==producer
    assert len(x['independent_original_baseline_scientific_files_byte_identical'])==7 and len(x['replay']['complete_files_compared'])==10
    for run in x['runs'].values():
        assert run['completion_marker']['producer']==producer and run['source_process']['process_exit_code']==0
        assert all(not p['same_identity_alive']for p in run['source_process']['owned_processes'])
        a=run['native_summary'];assert all(a[k]==v for k,v in dict(snps=15938,blocks=26,eigen_cells=3141494,optional_dense_ld_cells=10952008,sample_cells=4781400,stored_sample_records=1696155,full_iteration_parameter_cells=186000,final_numeric_values=79690,source_atof_coercions=0,original_last_sample_negative_zero_tokens=1).items())
        assert a['maximum_final_printed_error']<=0.50001e-6 and a['parameter_summary_independently_recomputed']is False
    assert all(t['exit']==0 for t in x['terminals'].values())
    w=read(ROOT/FOLDER/'R-EIGEN-WINDOWS-PORTABLE.json');assert w['producer']==producer and w['exit']==0 and w['original_reexecuted']is False
    c=read(ROOT/FOLDER/'R-EIGEN-NATIVE-CORRUPTION-REFUSALS.json');assert c['producer']==producer and len(c['cases'])==6 and c['original_bundle_unchanged']and c['test_copy_fully_restored']
    assert all(t['exit']==2 and t['test_only_manifests_resealed']and not t['original_reexecuted']for t in c['cases'])
    f=read(ROOT/FOLDER/'R-EIGEN-LINUX-REFUSALS.json');assert[t['exit']for t in f['cases']]==[3,3,3,2,2]and all(not t['completed']for t in f['cases'])
    assert all(not p['same_identity_alive']for t in f['cases']for p in t['owned_processes'])
    assert q['junit']==dict(tests=7,failures=0,errors=0,skipped=0)
    oracle=read(ROOT/FOLDER/'LIBC-NUMBER-REFERENCE.json');assert oracle['generator']==pin(ROOT/'tools/literature/gctb205/capture_libc_reference.py')and len(oracle['cases'])==22
    lock=read(ROOT/FOLDER/'TUTORIAL-DERIVED-REFERENCE-LOCK.json');gcs=read(ROOT/FOLDER/'TUTORIAL-DERIVED-REFERENCE-GCS.json')
    assert len(lock['files'])==60 and sum(v['bytes']for v in lock['files'].values())==79259681
    assert gcs['status']=='PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK'
    assert set(gcs['files'])==set(lock['files'])
    assert all(t['full_generation_readback_verified']and t['bytes']==lock['files'][n]['bytes']and t['sha256']==lock['files'][n]['sha256']and t['generation'].isdigit()for n,t in gcs['files'].items())
    assert all(q[k]is False for k in ['whole_GCTB_family_admitted','author_recipe_reproduced','convergence_or_biological_accuracy_validated','whole_goal_complete'])
    assert q['new_family_credit']==q['new_primary_review_credit']==0
    return dict(status=STATUS,complete_original_model_jobs=2,final_SNPs_per_job=15938,final_numeric_values_per_job=79690,new_family_credit=0)


def collect(a):
    x=read(ROOT/FOLDER/'R-EIGEN-WORKFLOW-EXECUTIONS.json');assert pin(a.jar)==x['producer']
    classes={}
    with zipfile.ZipFile(a.jar)as z:
        for n in z.namelist():
            if n.startswith('org/jlinalg/cli/Gctb')and n.endswith('.class'):
                raw=z.read(n);classes[n]=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
        for n in ['SOURCE-LOCK.json','README.md']:assert z.read('org/jlinalg/omics/gctb205/'+n)==(ROOT/'src/main/resources/org/jlinalg/omics/gctb205'/n).read_bytes()
    assert classes
    counts=dict(tests=0,failures=0,errors=0,skipped=0)
    for name in ['org.jlinalg.cli.GctbWorkflowTest','org.jlinalg.gwas.GctbPosteriorSamplesTest']:
        suite=ET.parse(a.junit/('TEST-'+name+'.xml')).getroot()
        for k in counts:counts[k]+=int(suite.attrib[k])
    q=dict(status=STATUS,source_files={n:pin(ROOT/n)for n in CODE},records={n:pin(ROOT/FOLDER/n)for n in RECORDS},producer=pin(a.jar),actual_compiled_workflow_classes=classes,junit=counts,
        original_control_subjects=378,source_reference_SNPs=15938,source_MAF_selected_summary_SNPs=15878,explicit_original_imputation_additional_SNPs=60,
        whole_GCTB_family_admitted=False,author_recipe_reproduced=False,convergence_or_biological_accuracy_validated=False,whole_goal_complete=False,new_family_credit=0,new_primary_review_credit=0,
        scope='Complete original R-eigen job and fresh byte-identical scientific replay, independent original baseline, native float SNP projection, portable Windows saved verification, five Linux refusals and six native corruption refusals. RC/S/sparse and paper-specific uses remain pending. No source-to-binary or execution authenticity claim. Software-control outputs are disposable after publication; retain source/fixtures and restore exact GCS references to NEW paths.')
    verify(q);assert not a.out.exists();a.out.write_text(json.dumps(q,indent=2)+'\n',encoding='utf8');return verify(q)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--check',type=Path)
    for n in ['jar','junit','out']:p.add_argument('--'+n,type=Path)
    a=p.parse_args();print(json.dumps(verify(read(a.check))if a.check else collect(a)))
