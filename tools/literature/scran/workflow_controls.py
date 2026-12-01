"""Qualify whole original scran operations and explicit no-result refusal cases."""
import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[3]


def pin(p):
    with p.open('rb') as s:
        return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(s,'sha256').hexdigest())


def put(p,value):
    with p.open('x',encoding='utf8',newline='\n') as out:
        out.write(json.dumps(value,indent=2,allow_nan=False)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['runtime','binding','jar','out']:
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--edition',choices=['1.28.2','1.30.2','1.34.0'],required=True)
    a=p.parse_args()
    assert a.out.is_absolute() and not a.out.exists()
    a.out.mkdir();rscript=a.runtime/'bin/Rscript';java=Path(os.environ['JAVA_HOME'])/'bin/java'
    env=dict(os.environ,PATH=str(a.runtime/'bin')+':/usr/bin:/bin',LC_ALL='C.UTF-8',LANG='C.UTF-8',TZ='UTC',
             R_ENVIRON_USER='/dev/null',R_PROFILE_USER='/dev/null',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    cases=[]
    def run(folder,argv,expected=0,environment=env):
        folder.mkdir();put(folder/'COMMAND.json',dict(argv=[str(x) for x in argv],expected_exit=expected))
        with (folder/'stdout.txt').open('xb') as o,(folder/'stderr.txt').open('xb') as e:
            result=subprocess.run([str(x) for x in argv],env=environment,stdin=subprocess.DEVNULL,stdout=o,stderr=e,timeout=3600)
        put(folder/'RESULT.json',dict(exit_code=result.returncode))
        if result.returncode!=expected:
            raise RuntimeError(str(folder)+' actual exit'+str(result.returncode)+' differs from'+str(expected)+'; inspect retained stdout/stderr')
    harness=ROOT/'tools/literature/scran/WholeWorkflowControls.R'
    run(a.out/'pure-generic-derivation',[rscript,'--vanilla',ROOT/'tools/literature/scran/GenericDefinitionTest.R',
        ROOT/'src/main/resources/org/jlinalg/omics/scran/original_guard.R'])
    fixture=a.out/'fixture';run(a.out/'make-fixture',[rscript,'--vanilla',harness,'--make-fixture',fixture,a.edition])
    dimensions=json.loads((fixture/'FIXTURE.json').read_bytes());assert dimensions['features']==2000 and dimensions['cells']==200
    sparse_dimensions=json.loads((fixture/'LARGE-SPARSE-FIXTURE.json').read_bytes())
    assert sparse_dimensions['features']==2000 and sparse_dimensions['cells']==100000
    template=json.loads((ROOT/'src/main/resources/org/jlinalg/omics/scran/request-example.json').read_bytes())
    template.update(edition=a.edition,runtime_binding=str(a.binding),input_sce_rds=str(fixture/'whole-sce.rds'),block_column=None)
    def request(op):
        d=copy.deepcopy(template);d['operation']=op
        if op!='VARIANCE_HVG':d['hvg_arguments']={}
        if op=='SNN_GRAPH':d.update(assay=None,reduced_dimension='PCA')
        if op=='MARKERS':d['groups_column']='group'
        return d
    positives=[]
    d=request('VARIANCE_HVG');positives.append(('whole-variance-default',d))
    d=request('VARIANCE_HVG');d['block_column']='patient';positives.append(('whole-variance-patient-block',d))
    d=request('VARIANCE_HVG');d['design_columns']=['covariate'];positives.append(('whole-variance-design',d))
    d=request('VARIANCE_HVG');d['hvg_arguments'].update(n=250,prop=.2);positives.append(('whole-variance-limited-hvgs',d))
    d=request('VARIANCE_HVG');d['input_sce_rds']=str(fixture/'whole-large-sparse-sce.rds')
    assert sparse_dimensions['stored_numeric_bytes']<d['maximum_numeric_bytes']<sparse_dimensions['dense_equivalent_numeric_bytes']
    positives.append(('whole-large-sparse-variance',d))
    for graph in ['rank','number','jaccard']:
        d=request('SNN_GRAPH');d['graph_arguments']=dict(k=10,type=graph);positives.append(('whole-graph-'+graph,d))
    for name,args,block,design in [('default',{},None,[]),('up',dict(direction='up'),None,[]),
            ('patient-block',dict(direction='up'),'patient',[]),('design',dict(direction='up'),None,['covariate']),
            ('wilcox',dict(test_type='wilcox'),None,[]),('binom',dict(test_type='binom'),None,[])]:
        d=request('MARKERS');d['marker_arguments']={k.replace('_','.'):v for k,v in args.items()};d['block_column']=block;d['design_columns']=design
        positives.append(('whole-markers-'+name,d))
    def native(name,d,exit_code):
        folder=a.out/name;folder.mkdir();file=folder/'request.json';put(file,d)
        run(folder/'native-command',[java,'-cp',a.jar,'org.jlinalg.cli.ScranToolsCli','--request',file,'--out',folder/'analysis'],exit_code)
        if exit_code==0:
            assert (folder/'analysis/COMPLETED.json').is_file()
            compare=folder/'original-comparison';compare.mkdir()
            run(folder/'original-command',[rscript,'--vanilla',harness,'--compare',file,folder/'analysis/bundle',compare/'COMPARISON.json'])
            comparison=json.loads((compare/'COMPARISON.json').read_bytes())
            expected_cells=100000 if name=='whole-large-sparse-variance' else 200
            assert comparison['status']=='PASS_WHOLE_ORIGINAL_SCRAN_RESULT_COMPARISON' and comparison['edition']==a.edition and comparison['features']==2000 and comparison['cells']==expected_cells
            run(folder/'saved-native-verification',[java,'-cp',a.jar,'org.jlinalg.cli.ScranToolsCli','--verify',folder/'analysis/bundle','--scratch',folder/'saved-verification'])
            return dict(case=name,exit_code=0,request=d,comparison=comparison,native_audit=json.loads((folder/'analysis/bundle/native-audit.json').read_bytes()),
                complete=json.loads((folder/'analysis/COMPLETED.json').read_bytes()),raw_original_result=pin(folder/'analysis/bundle/source/raw-original-result.rds'),
                source_namespace=json.loads((folder/'analysis/bundle/source/original-namespace.json').read_bytes())['function_count'])
        assert not (folder/'analysis/COMPLETED.json').exists()
        failure=json.loads((folder/'analysis/FAILURE.json').read_bytes());assert failure['status'].startswith('SKIP3' if exit_code==3 else 'FAIL2')
        assert (folder/'analysis/WARNINGS.md').is_file()
        process=folder/'analysis/bundle/process/process.json'
        process_record=json.loads(process.read_bytes()) if process.exists() else None
        source_file=folder/'analysis/bundle/SOURCE-FAILURE.json'
        source_failure=json.loads(source_file.read_bytes()) if source_file.exists() else None
        if exit_code==3:
            assert process_record is None, 'Missing prerequisites cannot start an original R process'
        else:
            assert process_record is not None and process_record['owned_live_after_cleanup']==[]
            assert process_record['owned_processes'] and process_record['status']=='FAIL2-retained-no-result'
            if name=='negative-owned-process-wall':
                assert 'wall-time capacity exceeded' in process_record['error']
                assert d['process_limits']['wall_millis']==100
            else:
                assert source_failure is not None and source_failure['status']=='FAIL2_NO_COMPLETE_ORIGINAL_SCRAN_RESULT'
                fragments={'negative-duplicate-cell':'anyDuplicated','negative-nonfinite-assay':'is.finite',
                    'negative-not-sce':'SingleCellExperiment','negative-missing-group-column':'colData',
                    'negative-confounded-design':'rank','negative-whole-cell-capacity':'maximum_cells',
                    'negative-whole-result-capacity':'maximum_result_rows'}
                assert fragments[name].lower() in source_failure['cause'].lower(), 'Refusal must exercise its declared cause'
        return dict(case=name,exit_code=exit_code,request=d,failure=failure,source_failure=source_failure,
                    process_record=process_record,complete_operation=False)
    try:
        for name,d in positives:
            record=native(name,d,0);cases.append(record);put(a.out/(name+'-CONTROL.json'),record);print('PASS',name,flush=True)
        negative=[]
        d=request('VARIANCE_HVG');d['runtime_binding']=str(a.out/'missing-binding.json');negative.append(('negative-missing-runtime',d,3))
        d=request('VARIANCE_HVG');d['input_sce_rds']=str(a.out/'missing-input.rds');negative.append(('negative-missing-input',d,3))
        d=request('VARIANCE_HVG');d['edition']='9.99.0';negative.append(('negative-unqualified-edition',d,3))
        for name,field in [('duplicate-cell','duplicate-cell.rds'),('nonfinite-assay','nonfinite-assay.rds'),('not-sce','not-sce.rds')]:
            d=request('VARIANCE_HVG');d['input_sce_rds']=str(fixture/field);negative.append(('negative-'+name,d,2))
        d=request('MARKERS');d['groups_column']='missing-column';negative.append(('negative-missing-group-column',d,2))
        d=request('MARKERS');d['design_columns']=['confounded'];negative.append(('negative-confounded-design',d,2))
        d=request('VARIANCE_HVG');d['maximum_cells']=1;negative.append(('negative-whole-cell-capacity',d,2))
        d=request('VARIANCE_HVG');d['maximum_result_rows']=1;negative.append(('negative-whole-result-capacity',d,2))
        d=request('VARIANCE_HVG');d['process_limits']['wall_millis']=100;negative.append(('negative-owned-process-wall',d,2))
        for name,d,code in negative:
            record=native(name,d,code);cases.append(record);put(a.out/(name+'-CONTROL.json'),record);print('PASS',name,flush=True)
        sources=[str(p.relative_to(ROOT)).replace('\\','/') for p in (ROOT/'src/main/java/org/jlinalg/cli').glob('Scran*.java')]
        sources+=[str(p.relative_to(ROOT)).replace('\\','/') for p in (ROOT/'src/main/resources/org/jlinalg/omics/scran').iterdir() if p.is_file()]
        sources+=['tools/literature/scran/WholeWorkflowControls.R','tools/literature/scran/GenericDefinitionTest.R','tools/literature/scran/workflow_controls.py','.github/workflows/scran-workflow-validation.yml','.github/workflows/scran-editions-validation.yml']
        report=dict(status='PASS_COMPLETE_ORIGINAL_SCRAN_WORKFLOW_CONTROLS',edition=a.edition,fixture=dimensions,large_sparse_fixture=sparse_dimensions,
            producing_jar=pin(a.jar),binding=pin(a.binding),cases=cases,positive_cases=len(positives),negative_cases=len(negative),
            files={n:pin(ROOT/n) for n in sorted(sources)},author_recipe_reproduced=False,whole_goal_complete=False)
        put(a.out/'QUALIFICATION-CONTEXT.json',report)
        print(json.dumps(dict(status=report['status'],whole_positive_cases=len(positives),refusal_cases=len(negative))),flush=True)
    except Exception as e:
        put(a.out/'FAILURE.json',dict(cause=str(e),completed_cases=len(cases),required_action='Read actual native/original stdout and stderr. Preserve this attempt; no source patch, input subset, version substitution or saved identity refresh. Diagnose before a NEW run.'))
        raise


if __name__=='__main__':
    main()
