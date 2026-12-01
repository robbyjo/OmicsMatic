"""Assemble qualification only from completed actual GLIMPSE control artifacts.

No analysis is launched. Qualification requires completed actual control records;
the metadata unit tests alone do not provide it. Source bindings are checked
without rewriting saved identities. Execution-history authentication and
source-to-binary reproducibility are not claimed. Keep the original API snapshots
and artifacts until this check passes.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile

import glimpse_workflow_catalog as catalog
import glimpse_source_audit as source


def fail_constant(value):
    raise ValueError('Nonfinite JSON metadata token: '+value)


def read(path):
    return json.loads(path.read_bytes(),parse_constant=fail_constant)


def digest(data):
    return dict(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())


def member(archive,name,maximum=32000000):
    entry=archive.getinfo(name)
    catalog.require(not entry.is_dir()and entry.file_size<=maximum,'Missing, nonregular or excessive complete artifact member: '+name)
    data=archive.read(name)
    catalog.require(len(data)==entry.file_size,'Incomplete artifact bytes: '+name)
    return data


def document(archive,name):
    return json.loads(member(archive,name),parse_constant=fail_constant)


def context(path,edition,run):
    catalog.require(path.name==f'glimpse-workflow-{edition}-{run}.zip','Actual context artifact filename/run differs')
    with zipfile.ZipFile(path)as archive:
        catalog.require(len(archive.infolist())<100000 and sum(x.file_size for x in archive.infolist())<=1000000000,
                        'Complete context artifact exceeds capacity')
        catalog.require(archive.testzip()is None and 'FAILURE.json'not in archive.namelist(),'Failed or corrupt context cannot qualify')
        report=document(archive,'COMPLETED.json')
        catalog.require(report['edition']==edition,'Context edition differs')
        complete=document(archive,'native-cohort/COMPLETED.json')
        catalog.require(complete==report['native_complete'],'Independent complete native cohort manifest differs')
        checked=0
        for entry in archive.infolist():
            if entry.is_dir()or not entry.filename.startswith('native-cohort/'):continue
            relative=entry.filename.removeprefix('native-cohort/')
            if relative=='COMPLETED.json':continue
            expected=complete['files'].get(relative)
            catalog.require(expected is not None and expected['kind']=='file','Unbound native diagnostic/output artifact member')
            actual=digest(member(archive,entry.filename,100000000))
            catalog.require(actual=={k:expected[k]for k in ['bytes','sha256']},'Complete native manifest/member identity differs: '+relative)
            checked+=1
        report['complete_native_results']=document(archive,'native-cohort/RESULTS.json')
        report['complete_native_inputs']=document(archive,'native-cohort/INPUTS.json')
        report['final_native_witness']=document(archive,'FINAL-NATIVE-BCF.json')
        report['native_warnings_sha256']=digest(member(archive,'native-cohort/WARNINGS.md'))
        refusal=report['complete_cohort_refusal_controls']
        frozen_refusal=document(archive,'REFUSAL-CONTROLS.json')
        if refusal==frozen_refusal:
            relation='EXACT_FROZEN_REFUSAL_RECORD'
        else:
            # The original controller retained the live history list in its
            # final nested refusal report. Its separately written refusal file
            # froze that list before the positive commands were appended.
            catalog.require({k:v for k,v in refusal.items()if k!='commands'}=={k:v for k,v in frozen_refusal.items()if k!='commands'},
                            'Independent refusal scientific/case record differs')
            prefix=frozen_refusal['commands'];final=refusal['commands']
            catalog.require(0<len(prefix)<len(final)and final[:len(prefix)]==prefix and final==report['commands']
                            and prefix[-1]['label']=='negative-owned-process-wall'and final[len(prefix)]['label']=='complete-native-cohort-workflow',
                            'Refusal history is not the exact frozen prefix of the actual append-only command history')
            relation='EXACT_FROZEN_PRE_POSITIVE_PREFIX_OF_ACTUAL_COMMAND_HISTORY'
        report['independent_refusal_control_snapshot']=frozen_refusal
        report['refusal_history_relation']=relation
        records=[]
        for case in refusal['cases']:
            prefix=case['case']+'/'
            catalog.require(prefix+'COMPLETED.json'not in archive.namelist(),'Refused cohort admitted a completed prefix')
            catalog.require(document(archive,prefix+'FAILURE.json')==case['failure'],'Refusal failure record differs')
            processes=[name for name in archive.namelist()if name.startswith(prefix+'workspace/')and name.endswith('/process.json')]
            catalog.require(len(processes)==case['original_processes'],'Actual refused original process population differs')
            for name in processes:
                record=document(archive,name)
                catalog.require(record['status']=='FAIL2-retained-no-result'and record['owned_live_after_cleanup']==[],
                                'Refused original process survived or became a completed result')
                records.append(dict(case=case['case'],process_record=record))
        report['refused_owned_process_records']=records
        report['artifact_evidence']=dict(file=path.name,identity=catalog.pin(path),native_manifest_members_checked=checked)
        return report


def focused_tests(private,run,jobs,head):
    path=private/f'TESTS-{run}.json';report=read(path);archive_path=path.with_suffix('.zip')
    catalog.require(catalog.pin(archive_path)['sha256']==report['artifact_sha256'],'Actual Linux test artifact differs')
    build=next(job for job in jobs if job['name']=='native-build')
    catalog.require(report['source_head']==head and report['producer_job']==build['id']and report['producer_status']=='success',
                    'Focused Linux tests came from another producer/source snapshot')
    suites=[]
    with zipfile.ZipFile(archive_path)as archive:
        catalog.require(archive.testzip()is None and sum(x.file_size for x in archive.infolist())<32000000,'Corrupt/excessive complete test artifact')
        for name in sorted(archive.namelist()):
            if not name.endswith('.xml'):continue
            raw=member(archive,name);test=ET.fromstring(raw)
            suites.append(dict(suite=test.attrib['name'],**{k:int(test.attrib[k])for k in ['tests','failures','errors','skipped']},
                               xml_sha256=hashlib.sha256(raw).hexdigest()))
    catalog.require(suites==report['suites'],'Complete actual Linux test-suite population differs')
    totals={key:sum(row[key]for row in suites)for key in ['tests','failures','errors','skipped']}
    catalog.require(totals==dict(tests=106,failures=0,errors=0,skipped=0),'All106 focused Linux tests must pass')
    return totals,report


def assemble(args):
    root=args.root.resolve();private=args.private.resolve();run=read(private/f'RUN-{args.run}.json');jobs=read(private/f'JOBS-{args.run}.json')
    catalog.require(run['id']==args.run and run['status']=='completed'and run['conclusion']=='success'
                    and len(jobs)==3 and all(job['status']=='completed'and job['conclusion']=='success'for job in jobs),
                    'Complete successful actual public run and all three jobs are required; no qualification written')
    head=run['head_sha'];catalog.require(re.fullmatch('[a-f0-9]{40}',head)is not None,'Require the exact immutable CI source commit')
    linux,test_report=focused_tests(private,args.run,jobs,head)
    windows=read(root/'docs/literature/glimpse-dispatch-validation/FOCUSED-TESTS-20261201.json')
    catalog.require(windows['source_head']==head and windows['windows']['totals']==linux,'Matching complete Windows test snapshot required')
    pins={}
    for name in catalog.SCIENTIFIC:
        raw=subprocess.check_output(['git','show',head+':'+name],cwd=root)
        catalog.require(digest(raw)==catalog.pin(root/name),'Current scientific/build source differs from the actual CI source commit: '+name)
        pins[name]=digest(raw)
    catalog.require(source.collect(root,args.xml_cache.resolve())==read(root/catalog.SOURCE_REVIEW),'All250 frozen primary XML roles must replay')
    contexts={edition:context(private/f'artifacts-{args.run}'/f'glimpse-workflow-{edition}-{args.run}.zip',edition,args.run)
              for edition in ['1.1.1','2.0.1']}
    qualification=dict(schema_version=1,status='PASS_SCOPED_ORIGINAL_GLIMPSE_PUBLIC_COHORTS',source_commit=head,
        public_run=dict(id=args.run,url=run['html_url'],head_sha=head,status=run['status'],conclusion=run['conclusion'],
                        jobs=[dict(id=job['id'],name=job['name'],conclusion=job['conclusion'])for job in jobs]),
        windows_tests=windows['windows']['totals'],linux_tests=linux,actual_windows_jar=windows['windows']['producing_jar'],
        actual_linux_jar=contexts['1.1.1']['producing_jar'],linux_test_artifact=test_report,contexts=contexts,
        source_pins=pins,source_review_pin=catalog.pin(root/catalog.SOURCE_REVIEW),primary_XMLs_checked=250,new_primary_reviews=3,
        native_helper_extra_family_credit=False,author_recipe_reproduced=False,biological_accuracy_proven=False,
        execution_history_authenticated=False,source_to_binary_reproducibility_proven=False,whole_goal_complete=False)
    catalog.qualified_sources(root,qualification)
    return qualification


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=catalog.ROOT)
    parser.add_argument('--private',type=Path,required=True);parser.add_argument('--run',type=int,required=True)
    parser.add_argument('--xml-cache',type=Path,required=True);arguments=parser.parse_args()
    try:
        result=assemble(arguments);target=arguments.root.resolve()/catalog.Q
        with target.open('xb')as output:output.write(catalog.encoded(result))
        print(json.dumps(dict(status=result['status'],run=arguments.run,qualified_editions=sorted(result['contexts']),catalog_credit=0,whole_goal_complete=False)))
    except Exception as failure:
        print('QUALIFICATION REFUSED: '+str(failure)+'\nNo catalog credit. Complete the actual original workflow controls and inspect their failures; do not refresh identities or substitute synthetic evidence.',file=sys.stderr)
        sys.exit(2)
