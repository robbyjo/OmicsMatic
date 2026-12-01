"""Admit one scoped original scran family and three complete primary role reviews.

All202 preceding families,2076 preceding reviews and raw extraction fields are
preserved. Exact interface inverses retain historical scientific source bytes.
"""
import argparse
import copy
import html
import json
import os
from pathlib import Path
import re
import zipfile

import glimpse_workflow_catalog as prior
import scran_dispatch_checkpoint as dispatch
import scran_source_audit as source
from ascat_catalog import checksums,verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/scran-workflow-admission'
VALIDATION='docs/literature/scran-catalog-validation'
Q=dispatch.Q;TESTS=VALIDATION+'/CATALOG-TESTS.json'
INTERFACE=VALIDATION+'/PUBLIC-INTERFACE-QUALIFICATION.json'
SOURCE_REVIEW='docs/literature/scran-source-audit/SOURCE-REVIEW.json'
GUIDE='docs/scran-development.md'
REVIEWS_COMPAT=DATA+'/scran-reviews-shared-source-compatibility.json'
COVERAGE=DATA+'/scran-workflow-coverage.json';PROOF=DATA+'/scran-workflow-validation.json'
NEW=[dispatch.COMPAT,REVIEWS_COMPAT,COVERAGE,PROOF]
ENTRY=dispatch.ENTRY;MEMBERS=['P051','P082','P087'];EDITIONS=['1.28.2','1.30.2','1.34.0']
SOURCE_COMMIT='94f9ac76a93208b97de74abe4cf79e7b2797c3e0';RUN_ID=46585732703
QUALIFIED_Q_PIN={'bytes': 11705, 'sha256': '1b4c0bed1536dbf0e6665d97f28029c5570a0bd2a37f90df3ff8d7f91c2c022d'}
NOTE=('Scoped original scran1.28.2,1.30.2 and1.34.0 modelGeneVar/getTopHVGs, buildSNNGraph and findMarkers operations. '
      'Each exact source is compiled unchanged over pinned R4.4.3 dependencies and239 final original definitions are checked. '
      'All42 complete original comparisons and33 intended-cause refusals passed;29 native tests passed on Windows and Linux, '
      'and nine complete saved bundles were verified on Windows without R using the identical producing JAR. '
      'Comparisons retain all2000 genes/200 cells of the original mockSCE fixture and a separate complete2000-gene/100000-cell '
      'sparse assay. All1693725 typed values and48000 metadata curve evaluations were compared. Legitimate missing results '
      'and empty HVG selections remain unchanged. Native Java HVG selection adds no extra family credit. '
      'P051 reports1.34.0 with patient-blocked variance/HVG selection, Jaccard SNN graph and upregulated markers. '
      'P082 code availability reports1.28.2 while its raw Methods near-name version stays null; its exact author design '
      'and literal effect threshold remain unresolved. Design selects the original linear-model branch and the source '
      'adds group terms; generic Welch testing is not substituted. P087 reports1.30.2 for SNN similarities. '
      'Normalization, PCA, Louvain/modularity, AUCell, cluster annotation and manual merges remain separate. '
      'No historical author environment, author recipe, whole-tool coverage, biological accuracy or whole paper is claimed.')
ACTION=('Use scran-tools --help and the guide. Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, '
        'source/diagnostics.json and original process stderr. Missing, forbidden or unsupported prerequisites: '
        'SKIP3/exit3; skip dependent analysis and separately provide the exact permitted Linux x86_64 runtime '
        'or whole trusted SCE input. Keep local WSL disabled. Invalid data, integrity, capacity, process or numerical '
        'failure: FAIL2/exit2; no completed result, diagnose before a NEW output. Analysis never installs or downloads. '
        'Retain original inputs and the real producing JAR for study results. Never repair identifiers/nonfinite values, '
        'subset an input to force a pass, infer author settings, substitute editions or refresh old bindings. '
        'P082 author-specific ambiguity remains open. Cell Ranger/ARC stay excluded; MaxQuant stays skipped/pending.')
NOTICE=('250 frozen papers;453 labels;492 providers;2744 observations;2079 reviewed uses and665 pending. '
        'There are203 scoped families (37 native,166 upstream) and229 missing labels. One scoped upstream scran '
        'family and three primary role reviews are added; all2076 earlier reviews and unrelated observations/providers '
        'remain unchanged. Native selection helpers add no extra family credit. Whole-paper and whole-goal completion remain open.')
SCIENTIFIC=sorted(read(ROOT/Q)['scientific_sources'])
CODE=['tools/literature/scran_workflow_catalog.py','tools/literature/test_scran_workflow_catalog.py',
      'tools/literature/scran_dispatch_checkpoint.py','tools/literature/scran_source_audit.py',
      'tools/literature/scran_release_source_audit.py','tools/literature/scran_author_source_audit.py',
      'tools/literature/scran/record_dispatch_tests.py',GUIDE,Q,TESTS,INTERFACE,SOURCE_REVIEW,
      'docs/literature/scran-source-audit/RELEASE-SOURCE-REVIEW.json',
      'docs/literature/scran-source-audit/P082-AUTHOR-SOURCE-REVIEW.json',
      dispatch.BEFORE+'/CHECKPOINT.json',dispatch.BEFORE+'/.gitattributes',dispatch.CLI,
      '.github/workflows/scran-dispatch-validation.yml',
      'src/test/java/org/jlinalg/cli/ScranDispatchTest.java',FOLDER+'/.gitattributes',VALIDATION+'/.gitattributes',
      VALIDATION+'/WINDOWS-INTERFACE-TESTS.json',VALIDATION+'/LINUX-INTERFACE-TESTS.json']
CODE+=[dispatch.BEFORE+'/'+name for name in dispatch.ORIGINALS.values()]
for edition in EDITIONS:
    CODE+=['docs/literature/scran-editions-validation/'+name+'-'+edition+'.json'
           for name in ['QUALIFICATION','ORIGINAL-WORKFLOW-CONTEXT','LINUX-TESTS']]
CODE+=['docs/literature/scran-editions-validation/WINDOWS-DEPENDENCY-TESTS.json']
CODE=sorted(set(CODE+SCIENTIFIC))
POSITIVE={'whole-variance-default','whole-variance-patient-block','whole-variance-design','whole-variance-limited-hvgs',
          'whole-large-sparse-variance','whole-graph-rank','whole-graph-number','whole-graph-jaccard','whole-markers-default',
          'whole-markers-up','whole-markers-patient-block','whole-markers-design','whole-markers-wilcox','whole-markers-binom'}
SKIPS={'negative-missing-runtime','negative-missing-input','negative-unqualified-edition'}
CAUSES={'negative-duplicate-cell':'anyDuplicated','negative-nonfinite-assay':'is.finite',
        'negative-not-sce':'SingleCellExperiment','negative-missing-group-column':'colData',
        'negative-confounded-design':'rank','negative-whole-cell-capacity':'maximum_cells',
        'negative-whole-result-capacity':'maximum_result_rows'}


def totals():
    value=prior.totals();value.update(reviewed_uses=2079,pending_uses=665,scoped_families=203,upstream=166,missing_labels=229);return value


def qualification(q):
    require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_SCRAN_ALL_REPORTED_EDITIONS',
            'Actual complete original scran edition qualification required')
    run=q['public_run']
    require(run['id']==RUN_ID and run['status']=='completed' and run['conclusion']=='success'
            and run['head_sha']==q['source_commit']==SOURCE_COMMIT,'Exact successful original source-bound matrix required')
    require(len(run['jobs'])==3 and {j['name'] for j in run['jobs']}=={'scran-'+v for v in EDITIONS}
            and all(j['conclusion']=='success' for j in run['jobs']),'All three original edition jobs must pass')
    require(q['windows_native_tests']==q['linux_native_tests_per_edition']==dict(tests=29,failures=0,errors=0,skipped=0),
            'Actual29-test native Windows and Linux records required')
    require(q['r_version']=='4.4.3' and set(q['editions'])==set(EDITIONS) and len(q['scientific_sources'])==49,
            'All exact editions and49 historical scientific sources required')
    require((q['total_complete_original_operations'],q['total_intended_cause_refusals'],q['total_windows_portable_saved_verifications'])==(42,33,9)
            and q['total_complete_original_typed_values_compared']==1693725 and q['total_metadata_curve_points_compared']==48000,
            'Complete original operation, refusal and saved-verification populations required')
    for edition,row in q['editions'].items():
        require((row['original_positive_cases'],row['refusal_cases'],row['windows_portable_saved_verifications'],row['namespace_definitions'])==(14,11,3,239)
                and row['r_packages']==(130 if edition=='1.34.0' else 132)
                and row['complete_original_typed_values_compared']==564575 and row['original_metadata_curve_points_compared']==16000,
                'Complete original edition evidence required: '+edition)
    require(all(q[key] is False for key in ['original_source_patched','namespace_modified_by_guard',
        'historical_author_environment_reproduced','author_recipe_reproduced','whole_goal_complete']) and q['catalog_credit']==0,
        'Historical execution evidence cannot acquire source patches, author claims or automatic catalog credit')


def original_context(c,edition,q):
    require(c['status']=='PASS_COMPLETE_ORIGINAL_SCRAN_WORKFLOW_CONTROLS' and c['edition']==edition
            and c['positive_cases']==14 and c['negative_cases']==11 and c['producing_jar']==q['actual_producing_jar'],
            'Whole original context with actual producing JAR required')
    require(c['fixture']['features']==2000 and c['fixture']['cells']==200 and c['fixture']['external_cell_or_gene_subset'] is False,
            'Complete original mockSCE fixture required')
    large=c['large_sparse_fixture']
    require((large['features'],large['cells'],large['stored_numeric_bytes'],large['dense_equivalent_numeric_bytes'])==(2000,100000,80000000,1600000000)
            and large['extra_input_subsets'] is False,'Complete separate sparse fixture required')
    require(c['author_recipe_reproduced'] is False and c['whole_goal_complete'] is False,'No author or whole-goal claim permitted')
    require(len(c['cases'])==25 and len({case['case'] for case in c['cases']})==25,'Every original case must appear once')
    positive=set();negative=set();typed=0;curves=0
    for case in c['cases']:
        name=case['case']
        if case['exit_code']==0:
            require(name in POSITIVE,'Unknown original positive case')
            cells=100000 if name=='whole-large-sparse-variance' else 200
            comparison=case['comparison'];audit=case['native_audit'];complete=case['complete']
            require(comparison['status']=='PASS_WHOLE_ORIGINAL_SCRAN_RESULT_COMPARISON' and comparison['edition']==edition
                    and comparison['features']==audit['features']==2000 and comparison['cells']==audit['cells']==cells
                    and comparison['all_result_rows_compared'] is True and comparison['extra_input_subsets'] is False
                    and comparison['author_recipe_reproduced'] is False and case['source_namespace']==239,
                    'Every complete original typed result and identity population must be compared')
            require(complete['status']=='COMPLETE_SCOPED_ORIGINAL_SCRAN_OPERATION' and complete['edition']==edition
                    and complete['producer']==q['actual_producing_jar'] and case['request']['edition']==edition,
                    'No version substitution or incomplete operation')
            require(comparison['complete_typed_values_checked']>=audit['numeric_values'],'Every original numeric value must be compared')
            typed+=comparison['complete_typed_values_checked'];curves+=comparison['original_metadata_curve_points_checked'];positive.add(name)
        else:
            code=3 if name in SKIPS else 2
            require(name in SKIPS|set(CAUSES)|{'negative-owned-process-wall'} and case['exit_code']==code
                    and case['complete_operation'] is False and case['failure']['status'].startswith('SKIP3' if code==3 else 'FAIL2'),
                    'All intended refusals must exclude a completed result')
            process=case['process_record']
            if code==3:require(process is None,'Missing prerequisites cannot start R')
            else:
                require(process is not None and process['status']=='FAIL2-retained-no-result' and process['owned_processes']
                        and process['owned_live_after_cleanup']==[],'Failed owned process must leave no surviving process')
                if name=='negative-owned-process-wall':
                    require('wall-time capacity exceeded' in process['error'] and case['request']['process_limits']['wall_millis']==100,
                            'Actual owned wall-time refusal required')
                else:
                    failure=case['source_failure']
                    require(failure['status']=='FAIL2_NO_COMPLETE_ORIGINAL_SCRAN_RESULT' and CAUSES[name].lower() in failure['cause'].lower(),
                            'Original refusal must exercise its declared cause')
            negative.add(name)
    require(positive==POSITIVE and negative==SKIPS|set(CAUSES)|{'negative-owned-process-wall'} and typed==564575 and curves==16000,
            'Exact complete comparison and refusal populations required')


def public_interface(interface,windows,linux):
    require(interface['status']=='PASS_SCRAN_PUBLIC_INTERFACE_PRESERVING_QUALIFIED_SCIENCE'
            and interface['windows_tests']==interface['linux_tests']==dict(tests=33,failures=0,errors=0,skipped=0)
            and interface['historical_scientific_sources_preserved']==49 and interface['original_runtime_execution_repeated'] is False,
            'Actual33-test public interface qualification on Windows and Linux required')
    run=interface['public_run']
    require(run['status']=='completed' and run['conclusion']=='success' and run['head_sha']==interface['source_commit']
            and re.fullmatch('[a-f0-9]{40}',run['head_sha']) and len(run['jobs'])==1
            and run['jobs'][0]['name']=='public-scran' and run['jobs'][0]['conclusion']=='success',
            'Actual successful source-bound public interface run required')
    require(windows['platform'].startswith('Windows-') and linux['platform'].startswith('Linux-'),
            'Both actual operating systems must be represented')
    require(windows['source_pins']==linux['source_pins']==interface['source_pins']
            and windows['actual_producing_jar']==linux['actual_producing_jar']==interface['actual_producing_jar'],
            'Exact tested sources and identical producing JAR required on both platforms')
    for record in [windows,linux]:
        require(record['status']=='PASS_ACTUAL_SCRAN_PUBLIC_INTERFACE_TESTS_ONLY' and record['tests']==interface['windows_tests']
                and record['historical_qualified_scientific_sources_unchanged'] is True
                and record['original_runtime_execution_repeated'] is False and record['scientific_analysis_performed'] is False,
                'Interface evidence cannot replace original scientific execution')
        require({name:row['exit_code'] for name,row in record['packaged_checks'].items()}==dict(help=0,discoverability=0,setup=0,invalid_request=2)
                and len(record['exported_setup_assets'])==18,'All packaged public-command checks required')
    require(windows['exported_setup_assets']==linux['exported_setup_assets'],'Exact setup assets must match on both platforms')


def qualified_sources(root,q):
    qualification(q);require(pin(root/Q)==QUALIFIED_Q_PIN,'The published historical qualification cannot be refreshed')
    view=dispatch.PriorRoot(root)
    require(set(q['scientific_sources'])==set(SCIENTIFIC) and all(pin(view/name)==value for name,value in q['scientific_sources'].items()),
            'Historical scientific source must remain exact through the literal interface inverse')
    for edition,row in q['editions'].items():
        path='docs/literature/scran-editions-validation/QUALIFICATION-'+edition+'.json'
        require(pin(root/path)==row['qualification'],'Historical per-edition qualification differs')
        record=read(root/path);context_path='docs/literature/scran-editions-validation/ORIGINAL-WORKFLOW-CONTEXT-'+edition+'.json'
        require(record['source_commit']==SOURCE_COMMIT and record['scientific_sources']==q['scientific_sources']
                and pin(root/context_path)==record['original_context'],'Exact original source and context required')
        context=read(root/context_path);original_context(context,edition,q)
        require(all(q['scientific_sources'].get(name)==value for name,value in context['files'].items()),'Original context source population differs')
        require(len(record['windows_portable_saved_verification'])==3 and all(x['exit_code']==0 and x['result']['source_reexecuted'] is False
                and x['result']['status']=='PASS_IMMUTABLE_COMPLETE_NATIVE_SCRAN_VERIFICATION' for x in record['windows_portable_saved_verification']),
                'Three actual complete Windows saved checks per edition required')
    require(read(root/dispatch.COMPAT)==dispatch.compatibility(root),'Literal public interface inverse differs')
    interface=read(root/INTERFACE)
    windows_path=VALIDATION+'/WINDOWS-INTERFACE-TESTS.json';linux_path=VALIDATION+'/LINUX-INTERFACE-TESTS.json'
    require(pin(root/windows_path)==interface['windows_record'] and pin(root/linux_path)==interface['linux_record'],
            'Actual public-interface test records changed')
    public_interface(interface,read(root/windows_path),read(root/linux_path))
    require(interface['public_interface_inverse']==dispatch.compatibility(root),'Tested public interface inverse differs')
    require(all(pin(root/name)==value for name,value in interface['source_pins'].items()),'Tested public interface source changed')


def archived_predecessor(root,before):
    view=dispatch.PriorRoot(root);require(read(root/dispatch.COMPAT)==dispatch.compatibility(root),'Literal public dispatcher inverse differs')
    base=read(root/prior.FOLDER/'BASELINE.json');folder=root/prior.FOLDER
    require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Preceding202-family source identities differ')
    prior.qualified_sources(view,read(root/prior.Q))
    require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Whole preceding archive differs')
    with zipfile.ZipFile(folder/'metadata-before.zip')as z:
        require(set(z.namelist())==set(META),'Whole preceding metadata archive population differs');older={n:z.read(n)for n in META}
    require({n:identity(v)for n,v in older.items()}==base['metadata'],'Preceding metadata bytes differ')
    registry=prior.archived_predecessor(view,older)
    expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q))
    require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact whole202-family predecessor transition differs')
    return registry


def transition(root,before,registry,q,audit=None):
    qualification(q);audit=read(root/SOURCE_REVIEW)if audit is None else audit
    require(audit['status']=='PASS_FROZEN_PRIMARY_XML_SCRAN_ROLE_CENSUS_ONLY'and audit['counts']==dict(papers=250,genuine_paper_tool_uses=3,
            software_paragraphs=6,unique_software_paragraph_texts=5,named_mentions=7,remaining_text_contexts=0,attribute_contexts=0),'Whole primary-role census required')
    papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in[0,1,2,7]];registry=copy.deepcopy(registry)
    verify_fixed_cohort(root,root/DATA,papers)
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Exact202-family predecessor arithmetic differs')
    old_reviews=copy.deepcopy(ledger['reviews']);require(len(old_reviews)==2076 and all(x['tool_id']!='scran'for x in old_reviews),'Prior review population differs')
    reviews={x['pmcid']:x for x in audit['proposed_reviews']};roles=audit['paper_roles']
    require(set(roles)==set(MEMBERS)and len(reviews)==3,'Exact three genuine primary reviews required')
    for pid in MEMBERS:
        paper=next(x for x in papers if x['paper_id']==pid);use=next(x for x in paper['tools']if x['tool_id']=='scran');role=roles[pid];reported=source.ROLES[pid];review=reviews[paper['pmcid']]
        require(role==reported and use['version_reported_near_name']==reported['raw_version'],
                'Exact reported editions and raw near-name fields must remain unchanged')
        require(review['doi']==paper['doi'] and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']==source.PARAGRAPHS[(pid,reported['index'])][0]
                and use['evidence_paragraph_index']==reported['index'],'Original DOI, anchor or paragraph index differs')
        require(review['use_summary']==reported['use_summary'] and review['implementation_scope_note']==reported['implementation_scope_note'],
                'Primary role summary and unresolved author scope must remain exact')
        expected_support=[dict(paragraph_index=x['paragraph_index'],section=x['section'],paragraph_sha256=x['paragraph_sha256'])
                          for x in audit['software_paragraphs']if x['paper_id']==pid and x['paragraph_index']!=reported['index']]
        require(review['supporting_evidence']==expected_support,'Complete named-context supporting evidence differs')
        use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),
                   review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census')
        ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-3]==old_reviews,'Earlier reviews changed')
    tool=next(x for x in inventory if x['id']=='scran');require(tool['implementation_status']=='missing'and tool['papers']==MEMBERS,'Whole original SCRAN membership differs')
    tool.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE,implementation_status='upstream-adapter-validated',
                implementation_source=ENTRY,implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,
                paper_role_qualification=roles,source_review_status='complete-frozen-primary-XML-named-context-census; scoped-original-operations-qualified; author-recipes-and-whole-paper-review-open')
    definition=next(x for x in registry if x['id']=='scran');definition.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE)
    summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
    for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
    summary.update(reviewed_tool_uses=2079,pending_tool_use_reviews=665,current_effective_registry=FOLDER+'/REGISTRY.json',scran_workflow_qualification=Q)
    require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole transition arithmetic differs')
    after=dict(before)
    for i,value in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
    prefix=('# Current original scran single-cell workflows\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+
            '\n\nSee [guide](../../scran-development.md) and [qualification](../scran-editions-validation/QUALIFICATION.json). Earlier notices remain retained history.\n\n---\n\n').encode()
    for name in META[3:7]:after[name]=prefix+before[name]
    aside='<aside id="scran-workflow-notice"><h2>Original scran variance, graph and marker workflows</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
    for name in META[8:]:
        page=before[name].decode();require('id="scran-workflow-notice"'not in page and'<body>'in page,'Repeated/unrecognised development report')
        if name==META[8]:
            match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
            require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole embedded predecessor differs')
            payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
        after[name]=page.replace('<body>','<body>'+aside,1).encode()
    coverage=dict(schema_version=1,tool_id='scran',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,new_family_credit=1,
                  new_native_family_credit=0,new_primary_review_credit=3,all2076_preceding_reviews_unchanged=True,raw_near_name_versions_unchanged=True,
                  whole_paper_reproduced=False,whole_goal_complete=False)
    return after,registry,coverage


def review_compatibility(before,after):
    old,new=json.loads(before),json.loads(after)
    require(new['reviews'][:-3]==old['reviews']and {k:v for k,v in old.items()if k!='reviews'}=={k:v for k,v in new.items()if k!='reviews'},'Only three qualified primary reviews may be appended')
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['scran'],
                scope='Three qualified primary role reviews appended; every preceding review and unrelated field preserved.',paths=[dispatch.delta(META[7],before,after)])


def proof_record():
    return dict(schema_version=1,status='SCOPED_ORIGINAL_SCRAN_REPORTED_EDITION_WORKFLOWS',qualification=Q,guide=GUIDE,source_review=SOURCE_REVIEW,totals=totals(),
                new_family_credit=1,new_native_family_credit=0,new_primary_review_credit=3,all2076_preceding_reviews_unchanged=True,literature_pages_published=False,whole_goal_complete=False)


def metadata_tests(root):
    tests=read(root/TESTS)
    require(tests['status']=='PASSED_SYNTHETIC_METADATA_PRESERVATION_TESTS_ONLY'and tests['tests']==9
            and tests['failures']==tests['errors']==tests['skipped']==0 and tests['qualifies_original_runtime']is False,
            'Nine metadata preservation tests must pass without claiming runtime qualification')
    names=['tools/literature/scran_workflow_catalog.py','tools/literature/test_scran_workflow_catalog.py']
    require(tests['source_sha256']=={name:pin(root/name)['sha256']for name in names},'Catalog verifier/test source changed after the saved test run')


def check(root):
    metadata_tests(root)
    folder=root/FOLDER;base=read(folder/'BASELINE.json')
    require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact metadata baseline differs')
    require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide changed');qualified_sources(root,read(root/Q))
    with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole predecessor archive population differs');before={n:z.read(n)for n in META}
    require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata bytes differ');registry=archived_predecessor(root,before)
    after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not the exact qualified transition')
    require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record(),'Whole registry/coverage/proof differs')
    require(read(root/REVIEWS_COMPAT)==review_compatibility(before[META[7]],after[META[7]]),'Only exact qualified ledger additions may use compatibility')
    verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
    previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes())
    require(len(sums)==995 and set(sums)==set(previous)|{Path(n).name for n in NEW},'Whole checksum population differs')
    changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated checksum changed')
    verify_sums(root,sums);return totals()


def apply(root,private,out,cache):
    require((not(root/FOLDER).exists()or {p.name for p in(root/FOLDER).iterdir()}=={'.gitattributes'})and out.is_relative_to(private)and not out.exists(),
            'Require new admission and private receipt paths; only preservation attributes may preexist')
    metadata_tests(root)
    require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Complete primary XML replay differs')
    require(dispatch.check(root)['totals']==prior.totals(),'Whole202-family predecessor differs')
    q=read(root/Q);qualified_sources(root,q);before={n:(root/n).read_bytes()for n in META};registry=read(root/prior.FOLDER/'REGISTRY.json')
    after,registry,coverage=transition(root,before,registry,q)
    previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==991,'Whole predecessor checksum population differs');verify_sums(root,sums)
    require(all((root/n).is_file()for n in CODE),'All qualified source/profile/test files required before mutation');out.mkdir();folder=root/FOLDER;folder.mkdir(exist_ok=True)
    with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
        for n,v in before.items():z.writestr(n,v)
    (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous)
    (folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),
        metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
    (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all2076_prior_reviews_preserved=True)))
    for i,(name,value)in enumerate(after.items()):
        require((root/name).read_bytes()==before[name],'Concurrent metadata mutation');stage=out/('stage-'+str(i));stage.write_bytes(value);os.replace(stage,root/name)
    for name,value in [(FOLDER+'/REGISTRY.json',registry),(REVIEWS_COMPAT,review_compatibility(before[META[7]],after[META[7]])),(COVERAGE,coverage),(PROOF,proof_record())]:(root/name).write_bytes(encoded(value))
    for name in [n for n in META if n.startswith(DATA+'/')]+NEW:sums[Path(name).name]=pin(root/name)['sha256']
    newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'SHA256SUMS'
    stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS')
    result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_SCRAN_FAMILY_THREE_PRIMARY_REVIEWS',totals=result,checksums=len(sums),whole_goal_complete=False)));return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--xml-cache',type=Path);parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache,'Apply requires private receipts and the whole primary XML cache')
        value=apply(args.root.resolve(),args.private.resolve(),args.out.resolve(),args.xml_cache.resolve())
    else:value=check(args.root.resolve())
    print(json.dumps(value,indent=2))
