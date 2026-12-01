"""Admit the qualified original GWAMA cohort profile and three complete source-role reviews.

Reconstruct the exact predecessor without another metadata archive. Historical
2.1 remains unavailable; the 2.2.2 log label never supplies historical credit.
"""
import argparse
import copy
from collections import Counter
import html
import json
import os
from pathlib import Path
import re

import clusterbuster_workflow_catalog as prior
import gwama_source_audit as source
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort

ROOT, DATA, META = prior.ROOT, prior.DATA, prior.META
read, pin, identity, encoded, require = prior.read, prior.pin, prior.identity, prior.encoded, prior.require
FOLDER='docs/literature/gwama-catalog-admission'
VALIDATION='docs/literature/gwama-catalog-validation'
Q='docs/literature/gwama-workflow-validation/QUALIFICATION.json'
Q_PIN=dict(bytes=384558,sha256='c8d57abf3d70ed637f560c4cee4bb41b0d568a2fff013d273dae04e7306f0efa')
SOURCE_REVIEW='docs/literature/gwama-source-audit/SOURCE-REVIEW.json'
SOURCE_REPLAY=VALIDATION+'/SOURCE-REPLAY.json'
TESTS=VALIDATION+'/CATALOG-TESTS.json'
GUIDE='docs/gwama-catalog.md'
ENTRY='src/main/java/org/jlinalg/cli/GwamaToolsCli.java'
PROFILE='GWAMA222_UNMODIFIED_GNU_STATIC_X64_V1'
SOURCE_SHA='f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a'
COVERAGE=DATA+'/gwama-workflow-coverage.json'
PROOF=DATA+'/gwama-workflow-validation.json'
REVIEWS_COMPAT=DATA+'/gwama-reviews-shared-source-compatibility.json'
NEW=[COVERAGE,PROOF,REVIEWS_COMPAT]
MEMBERS=['P074','P105','P128']
CASES=dict(zip(['quantitative_orientation_rejections_duplicates','random_orientation_rejections_duplicates',
 'input_gc_direct_imputed_complete_scan','binary_lower_ci_only','binary_random',
 'no_alleles_and_absent_optional_columns','indel_numeric_and_negative_snp_strand',
 'gzip_indel_distinct_negative_snp_reader','positional_aliases_duplicate_headers_all_filter_operators',
 'gzip_lf','gzip_crlf','gz_transparent_plain','overall_output_gc_odd','overall_output_gc_even',
 'sex_fixed_odd_and_even_stratum_gc','sex_random_even_gc','single_study_underflow_and_zero',
 'binary_display_overflow','literal_map_first_line_ignored_last_assignment_wins',
 'source_metadata_errors_still_contribute','empty_declared_cohort_retained','large_complete_1025_marker_9_cohort_random'],
 [(30,9,99),(30,9,99),(30,9,99),(18,6,66),(18,6,66),(15,5,55),(12,4,44),(12,4,44),
  (16,2,22),(12,6,66),(12,6,66),(12,6,66),(15,5,55),(18,6,66),(20,6,148),(24,6,162),
  (3,3,33),(2,2,22),(4,4,44),(15,5,55),(3,3,33),(8515,1025,11275)]))
NEGATIVES={**{name:3 for name in ['missing_runtime_skip3','historical_21_never_substituted_skip3',
 'unsupported_reader_skip3','missing_cohort_skip3','uninitialized_source_gc_filter_profile_skip3','unsupported_source_encoding_skip3']},
 **{name:2 for name in ['source_errors_explicit_reject_fail2','nan_suffix_fail2','atof_prefix_suffix_fail2',
 'unrecognized_final_gzip_mandatory_header_fail2','source_integer_overflow_fail2','source_sample_sum_overflow_fail2',
 'source_gc_sprintf_buffer_overflow_fail2','undefined_two_marker_sex_gc_fail2','forged_source_effect_native_verify_fail2',
 'forged_native_contribution_native_verify_fail2','dropped_final_source_marker_native_verify_fail2','changed_bound_binary_fail2']},
 **{'whole_population_capacity_'+name+'_fail2':2 for name in ['maximum_input_bytes','maximum_decoded_bytes',
 'maximum_input_rows','maximum_markers','maximum_cohorts','maximum_line_bytes','maximum_output_rows',
 'maximum_output_bytes','maximum_member_bytes','maximum_files']}}
NOTE=('Original unmodified GWAMA2.2.2 complete-cohort meta-analysis is available through a standalone Java workflow, '
 'with independent complete native input, contribution and numeric audits. It supports explicit quantitative/binary, fixed/random, allele, alias, filter, GC, sex and map options. '
 'Windows and Linux each passed22 complete original controls (8836 input rows,12685 numeric cells), fresh full original byte comparisons and28 refusal checks; all22 Windows bundles passed native verification on Linux. '
 'The selected2.2.2 runtime matches P074 edition but does not infer its commands or external LDSC/MAF/sensitivity steps. P105 edition/estimator settings remain unreported. '
 'P128 explicitly reports2.1: authentic historical2.1 is unresolved and dependent historical analysis is SKIP3, never supplied by the stale2.1 analysis-log label in2.2.2. '
 'The existing native mathematical component earns no extra family credit. Author recipes, biological replication and whole-paper validity remain open.')
REMAINING={
 'P074':'Selected2.2.2 matches the reported edition. Supply actual ancestry/sex/X strata and prepared summaries; study LDSC SE inflation, aggregate MAF and study-count exclusions, lead selection and literal0.05/261 random-effects sensitivity membership remain explicit separate steps. No BH rule, rounded0.0002 cutoff or command defaults are inferred.',
 'P105':'The paper reports GWAMA random effects without edition, estimator or command details. Explicit selection of current2.2.2 for new analyses is not historical verification. METAL fixed-effects/Q and same-direction nominal replication in at least two GWASs remain distinct procedures.',
 'P128':'SKIP3 for the reported historical GWAMA2.1 analysis until an authentic permitted runtime/source profile is separately resolved and qualified. Never infer2.1 from current2.2.2 log text. Japanese/Korean, EADB/FinnGen and meta-PRS summary combinations remain distinct; PRS construction, scaling and APOE exclusions remain separate.'}
ACTION=('Use org.jlinalg.cli.GwamaToolsCli and docs/gwama-workflows.md with the assembled producing JAR. Prepare a permitted exact original runtime separately, bind it and declare every cohort, option and capacity. Analysis never installs or downloads. '
 'Missing, forbidden or unsupported prerequisites/edition/profile: SKIP3/exit3; skip dependent analysis and supply the exact qualified prerequisite. P128 historical2.1 remains SKIP3. '
 'Invalid data, integrity, complete-population capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Read WARNINGS.md, FAILURE.json, PROCESS.json, all raw traces and both diagnostic/contribution ledgers, correct the cause and retry NEW paths. '
 'Choose the source-error policy explicitly. --verify checks captured whole inputs and native tables without reexecuting/authenticating C++; --replay-original executes the complete source cohort and compares11 complete files literally. '
 'Retain the identical producing JAR with actual studies. No identifier repair, automatic cohort selection, source patch, zero fill or historical-version substitution. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.')
NOTICE=('250 frozen papers;456 labels;495 providers;2751 observations;2094 reviewed uses and657 pending. '
 'There are206 scoped families (38 native,168 upstream) and230 missing labels. One GWAMA adapter family replaces method-overlap status and three primary reviews are appended; '
 'all2091 earlier reviews and every unrelated provider/use remain unchanged. No new native/helper, label or observation credit. Whole-goal completion remains open.')
CODE=sorted(set(['tools/literature/gwama_workflow_catalog.py','tools/literature/test_gwama_workflow_catalog.py',
 GUIDE,TESTS,Q,SOURCE_REVIEW,SOURCE_REPLAY,FOLDER+'/.gitattributes',VALIDATION+'/.gitattributes']+list(read(ROOT/Q)['source_files'])))

def totals():
    value=prior.totals();value.update(reviewed_uses=2094,pending_uses=657,scoped_families=206,upstream=168);return value

def controls(value):
    require(value['status']=='PASS_COMPLETE_PACKAGED_GWAMA_WORKFLOW_CONTROLS' and value['system'] in ['Windows','Linux'],'Actual complete packaged original controls required')
    require(len(value['cases'])==22 and {c['name']:(c['summary']['complete_input_rows'],c['summary']['retained_variants'],c['summary']['numeric_cells_compared']) for c in value['cases']}==CASES,'Every complete cohort/marker/numeric population required')
    require(value['complete_input_rows']==8836 and value['numeric_cells_compared']==12685,'Whole-population totals differ')
    for case in value['cases']:
        require(set(case['source_files'])=={'original.out','original.gc.out','original.err.out','original.log.out','stdout.log','stderr.log'} and all(isinstance(p['bytes'],int) and p['bytes']>=0 and re.fullmatch('[a-f0-9]{64}',p['sha256']) for p in case['source_files'].values()),'All six exact original traces required')
        require(case['summary']['original_reexecuted_by_native_verify'] is False and case['summary']['author_recipe_reproduced'] is False,'Saved verification is not execution authentication or an author recipe')
    commands=value['commands'];require(len(commands)==76 and len({c['label'] for c in commands})==76 and all(c['exit']==c['expected_exit'] for c in commands),'Every real packaged command and refusal must pass')
    require({c['label']:c['exit'] for c in commands if c['expected_exit']}==NEGATIVES,'All28 distinct failure/skip checks required')
    positives={c['label'] for c in commands if c['expected_exit']==0}
    require(positives=={'complete_original_'+n for n in CASES}|{'native_verify_'+n for n in CASES}|{'export_separate_preparation','bind_exact_permitted_runtime','fresh_complete_original_replay','native_verify_without_original_paths_or_runtime'},'Every original execution, saved verification and fresh replay required')
    replay=value['fresh_replay'];require(replay['source_reexecuted'] and len(replay['complete_files_compared'])==11 and len(set(replay['complete_files_compared']))==11 and replay['author_recipe_reproduced'] is False,'Complete literal original reexecution required')
    require(len(value['compiled_classes_matching_jar'])==22 and len({x['member'] for x in value['compiled_classes_matching_jar']})==22,'All22 compiled GWAMA classes must match the actual producing JAR')
    suites={s['name']:s for s in value['junit']};require(set(suites)=={'GwamaMathTest','GwamaWorkflowAuditTest'} and suites['GwamaMathTest']['tests']==12 and suites['GwamaWorkflowAuditTest']['tests']==9 and all(s['failures']==s['errors']==s['skipped']==0 for s in suites.values()),'Both complete native test suites required')

def qualification(q):
    require(q['schema_version']==1 and q['status']=='QUALIFIED_COMPLETE_SCOPED_ORIGINAL_GWAMA222_COHORT' and q['source_commit']=='14f7c4787e5b861eab4cd76db71a231ac9c64ebb','Frozen published workflow qualification required')
    require(q['complete_supported_cohort_profile_qualified'] and q['prior_19_source_identities_unchanged'],'Complete scoped profile and unchanged mathematical component required')
    for key in ['historical_gwama21_reproduced','entire_upstream_command_surface_qualified','author_recipe_reproduced','biological_dataset_validated','original_source_patched','upstream_source_or_binary_bundled','local_wsl_created_or_enabled','new_catalog_family_credit','whole_goal_complete']:
        require(q[key] is False,'Unsupported whole-surface, historical, source-patch or extra-credit claim: '+key)
    require(q['new_primary_reviews_admitted']==0 and q['original_edition']=='2.2.2' and q['literal_stale_analysis_log_label']=='2.1','Runtime edition and separate review credit must remain literal')
    controls(q['local_windows']);ci=q['github_ci'];require(ci['run']==46705322758 and ci['source_commit']==q['source_commit'] and ci['conclusion']=='success' and len(ci['jobs'])==3 and all(j['conclusion']=='success' for j in ci['jobs']),'All three exact-head CI jobs required')
    require(set(ci['platforms'])=={'Windows','Linux'},'Both actual original execution platforms required')
    lock=read(ROOT/'src/main/resources/org/jlinalg/omics/gwama-workflow/source-lock.json')
    for name,value in [('Windows',q['local_windows']),*ci['platforms'].items()]:
        controls(value);require(value['system']==name,'Original platform labels differ')
        b=value['source_build_record'];require(b['source_archive']==lock['source_archive'] and b['source_archive']['sha256']==SOURCE_SHA and b['complete_source_files']==lock['source_files'] and not b['original_source_patched'],'Complete unmodified original source identity required')
        require(value['source_runtime']==b['binary']==lock['qualified_runtime_profiles'][name]['binary'] and b['compiler_executable']==lock['qualified_runtime_profiles'][name]['compiler_executable'],'Exact qualified runtime/compiler provider required')
        require(b['literal_version_stdout']==lock['qualified_runtime_profiles'][name]['literal_version_stdout'] and b['literal_analysis_log_label']=='2.1' and not b['historical_gwama21_reproduced'],'Literal original version versus stale label differs')
    portable=ci['windows_capsules_verified_on_linux_with_identical_producer_jar']
    require(portable['status']=='PASS_ALL_WINDOWS_CAPSULES_NATIVE_VERIFIED_ON_LINUX' and portable['producer']==ci['platforms']['Windows']['producer'] and portable['complete_capsules']==22 and len(portable['cases'])==22 and {c['case'] for c in portable['cases']}==set(CASES) and all(c['exit']==0 and c['original_runtime_available'] is False for c in portable['cases']),'Every Windows capsule must pass on Linux without its original runtime')

def qualified_sources(root,q):
    qualification(q);require(pin(root/Q)==Q_PIN,'Frozen workflow qualification must not be refreshed')
    require(all(pin(root/n)==wanted for n,wanted in q['source_files'].items()),'Qualified scientific/shared source changed')
    require(pin(root/'docs/literature/gwama-math-validation/QUALIFICATION.json')==q['prior_native_mathematics_qualification'],'Mathematics qualification changed')
    audit=read(root/SOURCE_REVIEW);require(audit['paper_roles']==source.ROLES and audit['counts']==dict(papers=250,relevant_papers=3,paragraph_contexts=7,named_mentions=7,remaining_text_contexts=3,attribute_contexts=3,primary_review_candidates=3),'Complete frozen primary-source census required')

def predecessor(root):
    before,registry=prior.predecessor(root);prior.qualified_sources(root,read(root/prior.Q));prior.metadata_tests(root)
    folder=root/prior.FOLDER;baseline=read(folder/'BASELINE.json')
    require({n:identity(v) for n,v in before.items()}==baseline['metadata'] and {n:pin(root/n) for n in prior.CODE}==baseline['sources'],'Exact preceding reconstruction/source identity differs')
    require(pin(folder/'PREVIOUS-SHA256SUMS')==baseline['previous_checksums'],'Exact preceding checksum fixture differs')
    before,registry,coverage=prior.transition(root,before,registry,read(root/prior.Q))
    require(read(folder/'REGISTRY.json')==registry and read(root/prior.COVERAGE)==coverage and read(root/prior.PROOF)==prior.proof_record(),'Preceding catalog registry/coverage/proof differs')
    return before,registry

def source_replay(root,before,cache,out):
    require(not out.exists(),'Fresh labelled full-source replay receipt required');replay=source.collect(root,cache)
    require(replay==read(root/SOURCE_REVIEW),'All250 XMLs, named/remaining contexts, attributes and primary candidates must replay exactly')
    result=dict(status='PASS_COMPLETE_250_XML_GWAMA_SOURCE_REPLAY',counts=replay['counts'],source_census=pin(root/SOURCE_REVIEW),qualification=Q_PIN,
      preceding_metadata={n:identity(before[n]) for n in [META[0],META[7]]},review_ledger_read_by_census=False,raw_primary_text_published=False,whole_goal_complete=False)
    out.write_bytes(encoded(result));return result

def role(pid):
    return dict(copy.deepcopy(source.ROLES[pid]),primary_paragraph_sha256=source.CONTEXTS[(pid,source.ROLES[pid]['index'])],
      supporting_paragraphs=[dict(paragraph_index=i,paragraph_sha256=s) for (p,i),s in source.CONTEXTS.items() if p==pid and i!=source.ROLES[pid]['index']],
      selected_profile=PROFILE,selected_runtime_edition='2.2.2',selected_source_archive_sha256=SOURCE_SHA,
      reported_edition_matches_selected_runtime=pid=='P074',historical_author_runtime_qualified=False,
      reported_21_dependent_analysis_status='SKIP3_AUTHENTIC_HISTORICAL_21_UNRESOLVED' if pid=='P128' else 'NOT_A_REPORTED_21_ANALYSIS',
      new_analysis_profile_requires_explicit_choice=True,qualification=Q,exact_author_recipe_qualified=False,whole_paper_reproduced=False,remaining_scope=REMAINING[pid])

def transition(root,before,registry,q):
    qualification(q);audit=read(root/SOURCE_REVIEW)
    papers,inventory,summary,ledger=[json.loads(before[META[i]]) for i in [0,1,2,7]];verify_fixed_cohort(root,root/DATA,papers)
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Exact205-family predecessor required')
    registry=copy.deepcopy(registry);old_reviews=copy.deepcopy(ledger['reviews'])
    require(not any(r['tool_id']=='gwama' for r in old_reviews),'GWAMA review credit must be new and unique')
    for review in audit['primary_review_candidates']:
        paper=next(p for p in papers if p['pmcid']==review['pmcid']);pid=paper['paper_id'];use=next(u for u in paper['tools'] if u['tool_id']=='gwama');anchor=audit['anchors'][pid]
        require(use['evidence_paragraph_sha256']==review['evidence_paragraph_sha256']==anchor['paragraph_sha256'] and use['evidence_paragraph_index']==anchor['paragraph_index'] and use['version_reported_near_name']==source.ROLES[pid]['reported_version'] and review['doi']==paper['doi'],'Raw primary anchor, edition or identity differs')
        use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census',source_role_qualification=role(pid));ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-3]==old_reviews and len(ledger['reviews'])==2094,'Only three complete primary reviews may be appended')
    definition=next(t for t in registry if t['id']=='gwama');require(definition['current_coverage']=='method-overlap' and definition['existing_source']=='src/main/java/org/jlinalg/cli/MetaCli.java','Preceding generic method overlap required')
    definition.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE)
    tool=next(t for t in inventory if t['id']=='gwama');require(tool['implementation_status']=='method-overlap' and tool['papers']==MEMBERS,'Original three-paper GWAMA membership required')
    tool.update(copy.deepcopy(definition),implementation_status='upstream-adapter-validated',implementation_source=ENTRY,implementation_scope=NOTE,validation_note=NOTE,
      prior_method_overlap_source='src/main/java/org/jlinalg/cli/MetaCli.java',native_component_source='src/main/java/org/jlinalg/meta/GwamaMath.java',native_component_family_credit=0,
      workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,paper_role_coverage=copy.deepcopy(REMAINING),paper_role_qualification={pid:role(pid) for pid in MEMBERS},
      source_review_status='complete-frozen-primary-source-census; selected222-profile-qualified; historical21-and-author-recipes-open')
    summary.update(current_effective_registry=FOLDER+'/REGISTRY.json',gwama_workflow_qualification=Q,reviewed_tool_uses=2094,pending_tool_use_reviews=657,implementation_status_counts=dict(Counter(t['implementation_status'] for t in inventory)))
    for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
    require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole resulting catalog arithmetic differs')
    after=dict(before)
    for i,value in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
    prefix=('# Current GWAMA cohort workflow and paper roles\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [current GWAMA catalog scope](../../gwama-catalog.md). Earlier notices are retained history.\n\n---\n\n').encode()
    for name in META[3:7]:after[name]=prefix+before[name]
    aside=('<aside id="gwama-workflow-notice" class="gwama-current-notice"><h2>GWAMA 2.2.2 cohort meta-analysis available</h2><p>P074 reports 2.2.2; its LDSC, MAF and sensitivity steps remain explicit. P105 edition/commands are unreported. <strong>P128 reports historical 2.1: dependent analysis remains SKIP3.</strong></p><p><a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/gwama-workflows.md">Setup and commands</a></p><div data-current-actions class="gwama-current-actions"><strong>Warnings and required actions</strong><ul><li>Missing, forbidden or unsupported prerequisites/edition: <strong>SKIP3/exit3</strong>. Skip dependent analysis; supply the exact qualified prerequisite. The stale 2.1 log label is not a historical runtime.</li><li>Data, integrity, capacity or execution failure: <strong>FAIL2/exit2</strong>. No completed prefix; read WARNINGS.md and FAILURE.json, diagnose and retry new paths.</li></ul></div><details><summary>Scope, validation and remaining work</summary><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p>'+html.escape(ACTION)+'</p></details></aside>')
    style=('<style id="gwama-current-style">.gwama-current-notice,#gwama-history{box-sizing:border-box;max-width:1100px;width:calc(100% - 2rem);margin:1rem auto;padding:1rem;border:1px solid var(--border,#8798a0);border-radius:.6rem;overflow-wrap:anywhere}.gwama-current-notice h2{font-size:1.35rem;line-height:1.25;margin-top:0}.gwama-current-actions{border-left:.25rem solid #b7791f;padding-left:.75rem;margin:1rem 0}.gwama-current-actions ul{padding-left:1.2rem}.gwama-current-actions li+li{margin-top:.5rem}</style>')
    for name in META[8:]:
        page=before[name].decode();require('<body>' in page and 'id="gwama-workflow-notice"' not in page,'Repeated or unknown report layout')
        if name==META[8]:
            match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
            require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Preceding embedded metadata differs')
            payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
        head,body=page.split('<body>',1);marker='<site-header root="./"></site-header>';require(body.count(marker)==1 and '</head>' in head,'Exact site chrome boundary required')
        history,content=body.split(marker,1);require(history.startswith('<aside') and '<main' not in history,'Only preceding notices may be collapsed')
        after[name]=(head.replace('</head>',style+'</head>',1)+'<body>'+aside+'<details id="gwama-history"><summary>Earlier catalog notices (history)</summary>'+history+'</details>'+marker+content).encode()
    coverage=dict(schema_version=1,tool_id='gwama',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,per_paper_roles={pid:role(pid) for pid in MEMBERS},
      every_preceding_review_unchanged=True,raw_existing_extraction_fields_unchanged=True,unrelated_providers_and_uses_unchanged=True,new_family_credit=1,new_native_family_credit=0,new_primary_review_credit=3,recovered_observations=0,
      historical_gwama21_qualified=False,whole_gwama_package_admitted=False,author_recipe_reproduced=False,whole_goal_complete=False)
    return after,registry,coverage

def review_compatibility(before,after):
    old,new=json.loads(before),json.loads(after);require(new['reviews'][:-3]==old['reviews'] and len(new['reviews'])==len(old['reviews'])+3 and {k:v for k,v in old.items() if k!='reviews'}=={k:v for k,v in new.items() if k!='reviews'},'Only three complete primary reviews may be appended')
    # Reuse the exact-byte inverse builder only after its stronger two-review
    # shape precondition is replaced by the already checked three-review shape.
    import base64,gzip
    left,right=before.splitlines(keepends=True),after.splitlines(keepends=True);start=0
    while start<min(len(left),len(right)) and left[start]==right[start]:start+=1
    suffix=0
    while suffix<min(len(left),len(right))-start and left[-suffix-1]==right[-suffix-1]:suffix+=1
    old_end,new_end=len(left)-suffix,len(right)-suffix;raw=b''.join(left[start:old_end])
    edit=dict(after_start_line=start,after_end_line=new_end,after_chunk_sha256=identity(b''.join(right[start:new_end]))['sha256'],before_bytes=len(raw),before_chunk_sha256=identity(raw)['sha256'],before_gzip_base64=base64.b64encode(gzip.compress(raw,mtime=0)).decode())
    row=dict(path=META[7],before_bytes=len(before),before_sha256=identity(before)['sha256'],after_sha256=identity(after)['sha256'],edits=[edit]);require(prior.reverse_delta(after,row)==before,'Exact preceding review bytes cannot reconstruct')
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['gwama'],scope='Three complete GWAMA source-role reviews appended; every preceding review and unrelated field preserved.',paths=[row])

def proof_record():
    return dict(schema_version=1,status='SCOPED_ORIGINAL_GWAMA222_AND_COMPLETE_PRIMARY_ROLES',qualification=Q,source_review=SOURCE_REVIEW,source_replay=SOURCE_REPLAY,guide=GUIDE,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_primary_review_credit=3,historical_gwama21_qualified=False,literature_pages_published=False,author_recipe_reproduced=False,whole_goal_complete=False)

def metadata_tests(root):
    value=read(root/TESTS);names=['tools/literature/gwama_workflow_catalog.py','tools/literature/test_gwama_workflow_catalog.py']
    require(value['status']=='PASSED_GWAMA_METADATA_PRESERVATION_AND_ADMISSION_TESTS' and value['tests']==14 and value['failures']==value['errors']==value['skipped']==0 and value['source_sha256']=={n:pin(root/n)['sha256'] for n in names} and value['qualifies_original_runtime'] is False,'Passing source-bound preservation/admission controls required')

def check(root):
    metadata_tests(root);qualified_sources(root,read(root/Q));before,registry=predecessor(root);folder=root/FOLDER;baseline=read(folder/'BASELINE.json')
    require({n:identity(v) for n,v in before.items()}==baseline['metadata'] and {n:pin(root/n) for n in CODE}==baseline['sources'],'Bound complete reconstruction/source differs')
    require(pin(folder/'PREVIOUS-SHA256SUMS')==baseline['previous_checksums'],'Preceding exact checksums differ')
    after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==raw for n,raw in after.items()),'Current catalog differs from its exact scoped transition')
    require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record() and read(root/REVIEWS_COMPAT)==review_compatibility(before[META[7]],after[META[7]]),'Registry/coverage/proof/inverse differs')
    require(read(root/SOURCE_REPLAY)['status']=='PASS_COMPLETE_250_XML_GWAMA_SOURCE_REPLAY' and read(root/SOURCE_REPLAY)['counts']==read(root/SOURCE_REVIEW)['counts'],'Complete primary-source replay proof missing')
    previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());current=checksums((root/DATA/'SHA256SUMS').read_bytes())
    require(len(previous)==1003 and len(current)==1006 and set(current)==set(previous)|{Path(n).name for n in NEW},'Complete checksum population differs')
    changed={Path(n).name for n in META[:7]}
    for name,sha in previous.items():
        old=DATA+'/'+name;require((identity(before[old])['sha256'] if old in before else pin(root/DATA/name)['sha256'])==sha,'Preceding checksum cannot reconstruct: '+name);require(name in changed or current[name]==sha,'Unrelated checksum changed: '+name)
    verify_sums(root,current);return totals()

def apply(root,private,out,cache):
    require(out.is_relative_to(private) and not out.exists() and {p.name for p in (root/FOLDER).iterdir()}=={'.gitattributes'},'New admission/private paths required')
    metadata_tests(root);require(prior.check(root)==prior.totals(),'Whole live predecessor must verify before mutation');q=read(root/Q);qualified_sources(root,q);before,registry=predecessor(root)
    require(all((root/n).read_bytes()==v for n,v in before.items()),'Whole preceding metadata differs');out.mkdir();replay=source_replay(root,before,cache,out/'source-replay.json');(root/SOURCE_REPLAY).write_bytes(encoded(replay))
    after,registry,coverage=transition(root,before,registry,q);previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);verify_sums(root,sums);folder=root/FOLDER
    (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,metadata={n:identity(v) for n,v in before.items()},previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),sources={n:pin(root/n) for n in CODE},duplicate_metadata_archive_created=False)))
    (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v) for n,v in before.items()},after={n:identity(v) for n,v in after.items()},totals=totals())))
    for i,(name,raw) in enumerate(after.items()):
        require((root/name).read_bytes()==before[name],'Concurrent metadata change');stage=out/('stage-'+str(i));stage.write_bytes(raw);os.replace(stage,root/name)
    for name,value in [(FOLDER+'/REGISTRY.json',registry),(COVERAGE,coverage),(PROOF,proof_record()),(REVIEWS_COMPAT,review_compatibility(before[META[7]],after[META[7]]))]:(root/name).write_bytes(encoded(value))
    for name in [n for n in META[:7] if n.startswith(DATA+'/')]+NEW:sums[Path(name).name]=pin(root/name)['sha256']
    newline='\r\n' if previous.count(b'\n')==previous.count(b'\r\n') else '\n';stage=out/'SHA256SUMS';stage.write_bytes(''.join(sha+'  '+name+newline for name,sha in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS')
    result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ORIGINAL_GWAMA_CATALOG_ADMISSION',totals=result,checksums=len(sums),whole_goal_complete=False)));return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--apply',action='store_true');parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--xml-cache',type=Path);args=parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache,'Apply requires private receipts and all250 frozen XMLs');value=apply(args.root.resolve(),args.private.resolve(),args.out.resolve(),args.xml_cache.resolve())
    else:value=check(args.root.resolve())
    print(json.dumps(value,indent=2))
