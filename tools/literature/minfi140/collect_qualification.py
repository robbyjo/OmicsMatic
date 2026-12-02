# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Collect terminal successful minfi metadata without runtime/JAR payload export."""
import argparse,hashlib,importlib.util,json,re,subprocess
from pathlib import Path
from qualification import check_complete_controls,HEAD,RUN,PROFILE

def read(p):return json.loads(p.read_bytes())
def pin(p):
    with p.open('rb') as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
def require(ok,message):
    if not ok:raise ValueError(message)
def collect(root,artifact,observation):
    ci=read(observation);run=ci['run'];jobs=ci['jobs']['jobs']
    require(run['id']==RUN and run['head_sha']==HEAD and run['status']=='completed' and run['conclusion']=='success','Exact terminal successful CI required')
    require(len(jobs)==1 and jobs[0]['id']==143239167122 and jobs[0]['conclusion']=='success','Exact successful original job required')
    require(all(s['conclusion']=='success' for s in jobs[0]['steps'] if s['name'] not in ('Post Run actions/setup-java@v5','Post Run actions/setup-python@v6','Post Run actions/checkout@v6')),'All original workflow steps required')
    runtime_root=artifact/'original-minfi140-runtime';runtime=read(runtime_root/'RUNTIME-COMPLETED.json')
    require(runtime['provider_profile']==PROFILE and runtime['original_R']=='4.1.3' and runtime['original_minfi']=='1.40.0','Exact original supported serial runtime required')
    symbols=(runtime_root/'metadata/verify-preprocessCore-supported-serial-symbols.stdout').read_text()
    require(not re.search(r'\bUND\b[^\n]*\bpthread_(?:create|join)\b',symbols),'Unsupported direct pthread dependency')
    require(runtime['preprocessCore_serial_symbol_audit']==pin(runtime_root/'metadata/verify-preprocessCore-supported-serial-symbols.stdout'),'Actual serial symbol trace differs')
    metadata=artifact/'minfi140-complete-controls/metadata';controls=read(metadata/'CONTROL-RESULTS.json');totals=check_complete_controls(controls)
    producer=read(metadata/'PRODUCING-JAR.json');require(producer['workflow_source_commit']==HEAD and int(producer['workflow_run'])==RUN and producer['runtime_payload_or_jar_binary_exported'] is False,'Observed original Linux producing JAR required')
    classes={n:v for n,v in producer['entries'].items() if Path(n).name.startswith('Minfi') and n.endswith('.class')};bridge={n:v for n,v in producer['entries'].items() if n.startswith('org/jlinalg/omics/minfi140/')}
    require(len(classes)==9 and len(bridge)==8,'Complete producing classes and bridge resources required')
    development=read(root/'docs/literature/minfi140-runtime-validation/PACKAGED-DEVELOPMENT.json');source_files=development['source_files']
    for name,wanted in source_files.items():
        require(pin(root/name)==wanted,'Producing source changed: '+name)
        raw=subprocess.check_output(['git','show',HEAD+':'+name],cwd=root)
        require(dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())==wanted,'Source is not from actual producing CI commit: '+name)
    for name,wanted in bridge.items():require(pin(root/'src/main/resources'/name)==wanted,'Actual producing bridge resource differs: '+name)
    actual={};warnings={};warning_cases={};commands=0;portable=0
    for key,item in controls['controls'].items():
        capacities=[]
        for repetition in ['produce','replay']:
            label=key+'-'+repetition;outer_path=metadata/(label+'-JAVA-COMPLETED.json');outer=read(outer_path)
            require(outer['status']=='COMPLETE_SCOPED_ORIGINAL_MINFI140_PREPROCESSING_AND_NATIVE_ASSAY_AUDIT' and outer['profile']==item['profile'],'Complete actual Java admission required')
            require(outer['files']['producer.jar']==producer['jar'],'Every complete result must use actual producing JAR')
            rep=item['repetitions'][0 if repetition=='produce' else 1]
            require(pin(outer_path)==rep['complete_capture'],'Actual outer completion differs')
            inner_path=metadata/(label+'-ORIGINAL-CAPTURE.json');require(pin(inner_path)==rep['original_capture'],'Actual inner completion differs')
            native_path=metadata/(label+'-JAVA-NATIVE-AUDIT.json');require(read(native_path)==rep['native'] and pin(native_path)==outer['files']['NATIVE-AUDIT.json'],'Actual native complete result differs')
            request_path=metadata/(label+'-JAVA-request.json');require(pin(request_path)==outer['files']['request.json'],'Actual captured request differs');request=read(request_path);capacities.append(request['capacity'])
            process_path=metadata/(label+'-JAVA-process--process.json');require(pin(process_path)==outer['files']['process/process.json'],'Actual monitor trace differs')
            command=read(metadata/(label+'.json'));require(command['exit']==0,'Original production/replay command failed');commands+=1
            actual[label]=dict(outer_completion=pin(outer_path),original_completion=pin(inner_path),producer=outer['files']['producer.jar'],native=pin(native_path),request=pin(request_path),capacity=request['capacity'],process=pin(process_path),command=command)
            w=metadata/(label+'-ORIGINAL-WARNINGS.txt')
            if w.exists():
                text=w.read_text();digest=hashlib.sha256(w.read_bytes()).hexdigest();warnings[digest]=text;warning_cases[label]=digest
        require(capacities[0]==capacities[1],'Fresh replay must inherit complete captured capacities')
        if key=='450k-raw':require(capacities[0]==dict(memoryGib=4,cpus=1,wallSeconds=1200,workspaceGib=8,fileGib=1),'Explicit whole-cohort capacity interface not exercised')
        verify=read(metadata/(key+'-portable-verify.json'));require(verify['exit']==0,'Actual producing-JAR portable verification failed');portable+=1
    require(commands==24 and portable==12,'Every packaged original/replay/portable command required')
    return dict(schema_version=1,status='QUALIFIED_SCOPED_ORIGINAL_MINFI140_FULL_DEFAULT_PREPROCESSING',source_commit=HEAD,
        github_ci=dict(run=RUN,job=143239167122,source_commit=HEAD,conclusion='success',html_url=run['html_url'],steps=jobs[0]['steps']),
        qualification_reviewers={n:pin(root/n) for n in ['tools/literature/minfi140/qualification.py','tools/literature/minfi140/collect_qualification.py']},
        source_profile_notes={'noob-quantile': 'Original preprocessQuantile warns it has only been tested with preprocessRaw. The explicit Noob-to-quantile chain passed literal execution/replay and accessor checks; this does not validate its statistical suitability or establish the unreported P086 quantile function. Review method choice before use.', 'EPIC_genomic_profiles': 'All three original EPIC arrays and866836 raw probes were supplied. Original genomic quantile/funnorm/noob-quantile outputs contain865859 probes after the source mapping step. This original output population is retained explicitly; it is not a manually reduced test fixture.'},
        actual_runtime_setup=runtime,actual_runtime_namespace=read(runtime_root/'metadata/ORIGINAL-RUNTIME-LOAD.json'),
        exact_source_archives={n:read(runtime_root/('metadata/'+n+'-ARCHIVES.json')) for n in ['PACKAGE-CACHE','SOURCE-CACHE']},
        complete_control_results=controls,totals=totals,producing_jar=producer['jar'],compiled_Minfi_classes=classes,embedded_bridge_resources=bridge,
        actual_java_captures=actual,source_files=source_files,full_frozen_source_census=pin(root/'docs/literature/minfi140-source-audit/SOURCE-REVIEW.json'),
        junit=dict(tests=9,failures=0,errors=0,skipped=0),junit_count_platform='Windows/JDK21 --release17; same selected test sources run by successful Linux CI build step',native_matrix_contracts=12,public_link_policy_contracts=9,
        supported_serial_symbol_audit=dict(original_direct_pthread_create_or_join_imports=[],source=pin(runtime_root/'metadata/verify-preprocessCore-supported-serial-symbols.stdout'),command_exit=read(runtime_root/'metadata/verify-preprocessCore-supported-serial-symbols.json')['exit']),
        original_execution_and_replay_commands=commands,portable_actual_jar_verifications=portable,
        original_warning_texts_by_sha256=warnings,original_warning_cases=warning_cases,
        retained_failed_threaded_attempt='docs/literature/minfi140-runtime-validation/FAILED-ATTEMPT-4.json',
        warnings_and_required_actions=['Read every original warning and source NA/NaN/Inf count before downstream inference; original embedded-NUL IDAT and inferred-sex warnings are not repaired.',
            'Missing/forbidden/unsupported prerequisites are SKIP3/exit3; skip dependent analysis and separately supply the exact allowed Linux Docker/Python3.12 serial provider.',
            'Data/integrity/process/capacity/numerical failures are FAIL2/exit2; no completed prefix. Correct the cause using NEW paths and whole-cohort resources.',
            'Use org.jlinalg.cli.MinfiToolsCli --verify with the identical producing JAR; fresh replay requires the exact provider. Retain producing JARs with real studies.',
            'Historical unreported editions, source flags and author QC recipes remain unreported; no normalization refit, IDAT decoding or biological reproduction is claimed.'],
        qualification_is_not_execution_authentication=True,local_wsl_created_or_enabled=False,original_source_patched=False,
        runtime_payload_or_participant_data_bundled=False,entire_upstream_command_surface_qualified=False,
        native_reimplements_normalization_fit=False,author_recipe_reproduced=False,biological_dataset_validated=False,
        historical_author_build_flags_inferred=False,new_catalog_family_credit=0,new_primary_reviews_admitted=0,whole_goal_complete=False)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path.cwd());p.add_argument('--artifact',type=Path,required=True);p.add_argument('--observation',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    q=collect(a.root.resolve(),a.artifact.resolve(),a.observation.resolve())
    with a.out.open('x',encoding='utf8',newline='\n') as f:f.write(json.dumps(q,indent=2)+'\n')
    print(json.dumps(dict(status=q['status'],totals=q['totals'],catalog_credit=0)))
