"""Admit one qualified BOLT-LMM family and three source-bound primary reviews.

Preserve every earlier review, raw null near-name edition, fixed paper and
unrelated provider. Reconstruct the preceding catalog without another archive.
"""
import argparse
import copy
from collections import Counter
import html
import json
import os
from pathlib import Path
import re

import gwama_workflow_catalog as prior
import bolt_lmm_source_audit as source
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort

ROOT, DATA, META = prior.ROOT, prior.DATA, prior.META
read, pin, identity, encoded, require = prior.read, prior.pin, prior.identity, prior.encoded, prior.require
FOLDER = 'docs/literature/bolt-lmm-catalog-admission'
VALIDATION = 'docs/literature/bolt-lmm-catalog-validation'
Q = 'docs/literature/bolt-lmm-workflow-validation/QUALIFICATION.json'
Q_PIN = dict(bytes=141793, sha256='dda7f5feb6654333e52c4d3f9bc9ab3c162a835c974e61cae7c57929dd2b25c2')
SOURCE_REVIEW = 'docs/literature/bolt-lmm-workflow-development/SOURCE-REPLAY.json'
SOURCE_REPLAY, TESTS = VALIDATION + '/SOURCE-REPLAY.json', VALIDATION + '/CATALOG-TESTS.json'
GUIDE = 'docs/bolt-lmm-catalog.md'
ENTRY = 'src/main/java/org/jlinalg/cli/BoltLmmToolsCli.java'
OLD_ENTRY = 'src/main/java/org/jlinalg/gwas/RemlAssociationScanner.java'
COVERAGE, PROOF, REVIEWS_COMPAT = [DATA + '/bolt-lmm-workflow-' + n + '.json' for n in ['coverage', 'validation', 'reviews-shared-source-compatibility']]
NEW = [COVERAGE, PROOF, REVIEWS_COMPAT]
MEMBERS = ['P116', 'P132', 'P136']
PRODUCER = dict(bytes=245371929, sha256='657cd7623d788696d66122c2ea1b90a41c451145691fbfa60ef8297553d77877')
TOTALS = dict(complete_original_jobs=9, baseline_whole_table_comparisons=24, additional_whole_table_comparisons=2,
    complete_output_rows=37385, additional_bgen_input_rows=36, additional_bgen_retained_rows=34,
    baseline_fresh_replay_files_compared=64, additional_bgen_fresh_replay_passed=True,
    linux_packaged_commands=43, linux_positive_commands=15, linux_skip3_commands=6, linux_fail2_commands=22,
    windows_portable_capsules=3, windows_complete_original_jobs_verified=9, windows_missing_runtime_skip3_commands=2,
    compiled_bolt_classes_matching_each_producing_jar=20, original2_3_4_extra_quantitative_covariates=100)
POSITIVES = ['export-prerequisites', 'bind-real-original', 'execute-every-original-case', 'native-verify-every-case',
    'fresh-original-reexecution', 'verify-fresh-replay']
NEGATIVES = {**{n: 3 for n in ['unsupported-edition', 'missing-permitted-binding', 'unknown-source-flag']},
    **{n: 2 for n in ['complete-job-capacity', 'complete-input-byte-capacity', 'bad-plink-header',
    'later-job-failure-no-prefix', 'original-numerical-nonconvergence', 'reject-original-source-warnings',
    'real-original-map-error', 'reject-changed-captured-input', 'reject-wrong-statistic-probability-after-repin',
    'reject-numerical-warning-after-repin', 'preserve-existing-complete-output']}}
NOTE = ('Original BOLT-LMM quantitative association is available through a standalone Java workflow with exact Linux2.1 private prebuilt and2.3.4 GNU/OpenBLAS source providers. '
    'Nine complete original jobs passed:37385 output rows,26 complete original table comparisons, fresh original replay,43 packaged commands (15 positive,6 SKIP3,22 FAIL2), and native Windows verification of all9 jobs with the identical producing JAR and no original runtime. '
    'Explicit infinitesimal, default-CV and forced-mixture modes, PLINK/dosage/IMPUTE2 and the declared2.3.4 BGEN2 profile are covered. Native Java audits complete inputs, sample masks, variant coverage, printed numeric closure and solver traces; it does not independently refit the mixed model. '
    'P116 reports2.1 in supporting software lists; P136 reports2.3.4 in the supporting association paragraph; P132 edition and exact flags remain unreported. All three raw primary near-name editions remain null. '
    'The100-covariate synthetic control does not reconstruct P132 LOCO expression PCs. Original2.3.4 MKL prebuilt crashed on Ubuntu22.04; the GNU provider is an explicit independent choice, with no silent fallback. '
    'One upstream family replaces generic method overlap; native audit helpers earn no extra family credit. Author recipes, BOLT-REML, logistic analyses, whole-package and biological replication remain open.')
REMAINING = {
    'P116': 'Reported2.1 is available through the qualified private prebuilt profile, subject to its academic noncommercial terms. Supply actual DAC genotypes and prepared92 quantitative traits; sex-specific inverse-normal transformation and age GAM remain separate. Exact BOLT flags, priors and author inputs are unreported. The primary anchor edition remains null;2.1 comes from supporting software lists.',
    'P132': 'Edition is unreported: explicitly select a qualified2.1 or2.3.4 profile for a new analysis without inferring the historical runtime. Supply prepared quantitative traits or transcript abundances and all specified covariates, including actual100 LOCO expression PCs. The synthetic100-covariate control is interface validation only. Gene-specific1Mb cis selection, barcode-CH logistic analysis, STAR/kallisto, public eQTL/sQTL screening and meta-analysis remain separate.',
    'P136': 'Reported2.3.4 is available through the explicit qualified GNU/OpenBLAS source profile; do not substitute the crashing MKL prebuilt. Supply medication/QC-adjusted residualized and rank-normalized phenotypes with no additional BOLT covariates. Exact prior/flags remain unreported. Nonconvergence is FAIL2; retain the failed BOLT attempt and explicitly run the separately reported PLINK2 fallback after PI_HAT>0.25 exclusion. Sex/X strata, METAL and post-meta MAF/heterogeneity filtering remain separate. The primary anchor edition remains null;2.3.4 comes from its supporting paragraph.'}
ACTION = ('Use org.jlinalg.cli.BoltLmmToolsCli with an assembled producing JAR and docs/bolt-lmm-workflows.md. Analysis never installs or downloads. Separately prepare and bind an exact permitted Linux runtime; use explicit gnu-openblas-source for2.3.4. Windows supports native saved verification, not original execution. '
    'Missing, forbidden or unsupported prerequisites/edition/profile: SKIP3/exit3; skip dependent analysis and supply the exact qualified prerequisite. '
    'Invalid data, integrity, complete-population capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Original nonconvergence can return0 and still fails Java auditing. Read WARNINGS.md, FAILURE.json, PROCESS.json, all source traces and native diagnostic tables, correct the cause and retry NEW paths. '
    'Choose the diagnostic policy explicitly. --verify checks complete captured inputs and native tables without authenticating original execution; --replay-original executes all original jobs again. Retain the identical producing JAR with actual studies. '
    'No silent PLINK fallback, source patch, phenotype transformation, identifier repair or historical-version inference. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.')
NOTICE = ('250 frozen papers;456 labels;495 providers;2751 observations;2097 reviewed uses and654 pending. '
    'There are207 scoped families (38 native,169 upstream) and230 missing labels. One BOLT-LMM upstream family replaces method-overlap status and three primary reviews are appended; '
    'all2094 earlier reviews and every unrelated provider/use remain unchanged. No new native/helper, label or observation credit. Whole-goal completion remains open.')
CODE = sorted(set(['tools/literature/bolt_lmm_workflow_catalog.py', 'tools/literature/test_bolt_lmm_workflow_catalog.py',
    'tools/literature/bolt_lmm/check_catalog_ui.cjs', GUIDE, TESTS, Q, SOURCE_REVIEW, SOURCE_REPLAY,
    FOLDER + '/.gitattributes', VALIDATION + '/.gitattributes'] + list(read(ROOT / Q)['source_files'])))


def totals():
    value = prior.totals()
    value.update(reviewed_uses=2097, pending_uses=654, scoped_families=207, upstream=169)
    return value


def qualification(q):
    require(q['schema_version'] == 1 and q['status'] == 'QUALIFIED_COMPLETE_SCOPED_ORIGINAL_BOLT_LMM_QUANTITATIVE_ASSOCIATIONS'
        and q['source_commit'] == '4873d706f668ea2a634ad4aefc43f09440d5ecfb', 'Exact published workflow qualification required')
    require(q['complete_supported_quantitative_workflow_qualified'] and q['original_source_baseline_identities_unchanged']
        and q['qualification_is_not_execution_authentication'], 'Scoped complete original qualification required')
    for key in ['local_wsl_created_or_enabled', 'original_source_patched', 'upstream_binary_or_participant_data_bundled',
        'entire_upstream_command_surface_qualified', 'native_reimplements_bolt_model_fit', 'author_recipe_reproduced',
        'biological_dataset_validated', 'whole_goal_complete']:
        require(q[key] is False, 'Unsupported scope claim: ' + key)
    require(q['new_catalog_family_credit'] == q['new_primary_reviews_admitted'] == 0 and q['totals'] == TOTALS,
        'Frozen scientific qualification earns no independent catalog credit')
    require(set(q['junit']) == {'2.1', '2.3.4'} and all(v == dict(tests=9, failures=0, errors=0, skipped=0,
        complete_frozen_original_rows=33260, source_probability_pairs=91460) for v in q['junit'].values()), 'Both complete native test populations required')
    ci = q['github_ci']
    require(ci['run'] == 46729793662 and ci['source_commit'] == q['source_commit'] and ci['conclusion'] == 'success'
        and {(j['id'], j['name'], j['conclusion']) for j in ci['jobs']} == {
        (142937704689, 'original (2.1, prebuilt)', 'success'), (142937705188, 'original (2.3.4, gnu-openblas-source)', 'success'),
        (142942198858, 'portable (2.1)', 'success'), (142942198928, 'portable (2.3.4)', 'success')} and len(ci['jobs']) == 4,
        'All four exact-head original/portable CI jobs required')
    require(set(ci['original_linux']) == set(ci['linux_capsules_native_verified_on_windows_with_identical_jar']) == {'2.1', '2.3.4'}, 'Both actual editions required')
    providers = read(ROOT / 'src/main/resources/org/jlinalg/omics/bolt-lmm-workflow/providers.json')['providers']
    for edition, value in ci['original_linux'].items():
        modern = edition == '2.3.4'
        require(value['status'] == 'PASS_ACTUAL_PACKAGED_BOLT_ORIGINAL_ASSOCIATIONS_VERIFICATION_REPLAY_AND_REFUSALS'
            and value['edition'] == edition and value['provider'] == ('gnu-openblas-source' if modern else 'prebuilt')
            and value['producer'] == PRODUCER, 'Actual qualified producing JAR and explicit provider required')
        require((value['complete_original_cases'], value['complete_original_output_rows'], value['exact_original_tables_compared'],
            value['complete_replay_files_compared']) == (4, 16630, 12, 32), 'No prefix of original tables, rows or replay admitted')
        expected = {n: 0 for n in POSITIVES} | NEGATIVES
        if modern:
            expected.update({n: 0 for n in ['complete-bgen-source-mean-info-path', 'verify-complete-bgen', 'replay-complete-bgen']})
        require({r['label']: r['exit'] for r in value['commands']} == expected and len(value['commands']) == len(expected)
            and (value['positive_commands'], value['skip3_commands'], value['fail2_commands']) == (9 if modern else 6, 3, 11), 'Every actual packaged execution and refusal required')
        require(len(value['compiled_classes']) == 20 and all(n.startswith('org/jlinalg/cli/BoltLmm') and n.endswith('.class')
            and isinstance(p['bytes'], int) and p['bytes'] > 0 and re.fullmatch('[a-f0-9]{64}', p['sha256']) for n, p in value['compiled_classes'].items()), 'All20 compiled classes must match actual producing JAR')
        require(value['original_nonconvergence_process']['process_exit_code'] == 0 and value['author_recipe_reproduced'] is False
            and value['new_family_credit'] == 0 and value['whole_goal_complete'] is False, 'Original zero-exit nonconvergence and scope must remain explicit')
        build = value['source_build_record']; provider = providers[edition]
        require(build['edition'] == edition and build['system'] == 'Linux' and build['architecture'] == 'x86_64'
            and build['provider'] == provider['provider'] and build['runtime_files'] == provider['runtime_files']
            and build['source_build'] == provider['source_build'] and build['original_files_modified'] is False,
            'Exact original binary, compiler, dependencies and unmodified source provider required')
        require(modern or build['academic_noncommercial_acknowledged'], 'Private2.1 academic acknowledgement required')
        processes = value['complete_positive_original_processes']
        require({n: len(v) for n, v in processes.items()} == ({'complete-original-jobs': 4, 'fresh-replay': 4, 'bgen-complete': 1, 'bgen-replay': 1} if modern else {'complete-original-jobs': 4, 'fresh-replay': 4})
            and all(p['process_exit_code'] == 0 for rows in processes.values() for p in rows), 'All complete original positive jobs and replays required')
        if modern:
            extra = value['additional_bgen']; summary = extra['complete_native_summary']
            require(extra['explicit_extra_quantitative_columns'] == 100 and extra['original_expression_pcs_reconstructed'] is False
                and extra['independent_complete_original_tables_compared'] == 2 and extra['exact_hardcall_cross_format_cells'] == 448,
                'Full BGEN direct-original comparison and100 synthetic covariates required')
            require(summary['complete_output_rows'] == 4125 and summary['complete_output_cells'] == 66000
                and summary['input_census']['formats'] == {'bed': {'complete_input_rows': 4096, 'expected_output_rows': 4091}, 'bgen': {'complete_input_rows': 36, 'expected_output_rows': 34}}
                and summary['native_recomputes_mixed_model_fit'] is False and summary['author_recipe_reproduced'] is False,
                'Full BGEN populations and source-fitted scope required')
        else:
            require(value['additional_bgen'] is None, 'No unqualified2.1 BGEN claim')
        portable = ci['linux_capsules_native_verified_on_windows_with_identical_jar'][edition]
        expected_capsules = [('main', 4), ('bgen', 1)] if modern else [('main', 4)]
        require(portable['status'] == 'PASS_EVERY_LINUX_BOLT_JOB_NATIVE_VERIFIED_ON_WINDOWS' and portable['producer'] == value['producer']
            and portable['edition'] == edition and [(r['capsule'], r['complete_jobs']) for r in portable['capsules']] == expected_capsules
            and all(r['exit'] == 0 and r['original_runtime_present'] is False for r in portable['capsules'])
            and portable['windows_analysis_exit'] == 3 and portable['implicit_installation'] is False,
            'Every complete Linux capsule must verify on Windows with identical JAR and no original runtime')


def qualified_sources(root, q):
    qualification(q)
    require(pin(root / Q) == Q_PIN and len(q['source_files']) == 27
        and all(pin(root / n) == wanted for n, wanted in q['source_files'].items()), 'Frozen qualification and all27 sources/fixtures must remain unchanged')
    baseline = q['prior_original_control_baseline']
    require(pin(root / baseline['path']) == {k: baseline[k] for k in ['bytes', 'sha256']}, 'Original provider baseline changed')
    require(all(pin(root / n) == wanted for n, wanted in read(root / baseline['path'])['source_files'].items()), 'Preceding original provider source identity changed')
    audit = read(root / SOURCE_REVIEW)
    require(audit['paper_roles'] == source.ROLES and audit['counts'] == dict(papers=250, relevant_primary_use_papers=3,
        availability_only_papers=1, alternative_tool_listing_papers=1, paragraph_contexts=10, named_mentions=10,
        remaining_text_contexts=0, attribute_contexts=0, primary_review_candidates=3), 'Complete frozen primary census required')


def predecessor(root):
    before, registry = prior.predecessor(root)
    prior.qualified_sources(root, read(root / prior.Q)); prior.metadata_tests(root)
    folder = root / prior.FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n: identity(v) for n, v in before.items()} == baseline['metadata'] and {n: pin(root / n) for n in prior.CODE} == baseline['sources'], 'Exact preceding catalog reconstruction/source differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Exact preceding checksum fixture differs')
    before, registry, coverage = prior.transition(root, before, registry, read(root / prior.Q))
    require(read(folder / 'REGISTRY.json') == registry and read(root / prior.COVERAGE) == coverage and read(root / prior.PROOF) == prior.proof_record(), 'Preceding registry/coverage/proof differs')
    return before, registry


def source_replay(root, before, cache, out):
    require(not out.exists(), 'Fresh labelled full-source replay required')
    replay = source.collect(root, cache)
    require(replay == read(root / SOURCE_REVIEW), 'All250 XMLs, named/remaining contexts, attributes and primary candidates must replay exactly')
    result = dict(status='PASS_COMPLETE_250_XML_BOLT_LMM_SOURCE_REPLAY', counts=replay['counts'], source_census=pin(root / SOURCE_REVIEW), qualification=Q_PIN,
        preceding_metadata={n: identity(before[n]) for n in [META[0], META[7]]}, review_ledger_read_by_census=False, raw_primary_text_published=False, whole_goal_complete=False)
    out.write_bytes(encoded(result)); return result


def role(pid):
    reported = source.ROLES[pid]['reported_version']
    return dict(copy.deepcopy(source.ROLES[pid]), raw_version_reported_near_name=None,
        primary_paragraph_sha256=source.CONTEXTS[(pid, source.ROLES[pid]['index'])],
        supporting_paragraphs=[dict(paragraph_index=i, paragraph_sha256=s) for (p, i), s in source.CONTEXTS.items() if p == pid and i != source.ROLES[pid]['index']],
        available_runtime_profiles={'2.1': 'prebuilt', '2.3.4': 'gnu-openblas-source'}, selected_runtime_edition=reported,
        reported_edition_available_in_qualified_workflow=reported is not None, new_analysis_profile_requires_explicit_choice=True,
        historical_author_runtime_authenticated=False, qualification=Q, exact_author_recipe_qualified=False,
        whole_paper_reproduced=False, remaining_scope=REMAINING[pid])


def transition(root, before, registry, q):
    qualification(q); audit = read(root / SOURCE_REVIEW)
    papers, inventory, summary, ledger = [json.loads(before[META[i]]) for i in [0, 1, 2, 7]]
    verify_fixed_cohort(root, root / DATA, papers)
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), 'Exact206-family predecessor required')
    registry = copy.deepcopy(registry); old_reviews = copy.deepcopy(ledger['reviews'])
    require(not any(r['tool_id'] == 'bolt-lmm' for r in old_reviews), 'BOLT reviews must be new and unique')
    require(len(audit['primary_review_candidates']) == 3, 'Three primary-use candidates required')
    for review in audit['primary_review_candidates']:
        paper = next(p for p in papers if p['pmcid'] == review['pmcid']); pid = paper['paper_id']
        use = next(u for u in paper['tools'] if u['tool_id'] == 'bolt-lmm'); anchor = audit['anchors'][pid]
        require(use['evidence_paragraph_sha256'] == review['evidence_paragraph_sha256'] == anchor['paragraph_sha256']
            and use['evidence_paragraph_index'] == anchor['paragraph_index'] and use['version_reported_near_name'] is None
            and anchor['raw_version_reported_near_name'] is None and anchor['semantic_reported_version'] == source.ROLES[pid]['reported_version']
            and review['doi'] == paper['doi'], 'Raw null edition, primary anchor or separate semantic edition differs')
        use.update(use_summary=review['use_summary'], implementation_scope_note=review['implementation_scope_note'],
            supporting_evidence=copy.deepcopy(review['supporting_evidence']), review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',
            evidence_selection='individually-reviewed-complete-named-context-census', source_role_qualification=role(pid))
        ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-3] == old_reviews and len(ledger['reviews']) == 2097, 'Only three complete primary reviews may be appended')
    definition = next(t for t in registry if t['id'] == 'bolt-lmm')
    require(definition['current_coverage'] == 'method-overlap' and definition['existing_source'] == OLD_ENTRY, 'Preceding generic method overlap required')
    definition.update(current_coverage='upstream-adapter-validated', existing_source=ENTRY, coverage_note=NOTE)
    tool = next(t for t in inventory if t['id'] == 'bolt-lmm')
    require(tool['implementation_status'] == 'method-overlap' and tool['papers'] == MEMBERS, 'Original three-paper BOLT membership required')
    tool.update(copy.deepcopy(definition), implementation_status='upstream-adapter-validated', implementation_source=ENTRY,
        implementation_scope=NOTE, validation_note=NOTE, prior_method_overlap_source=OLD_ENTRY, native_component_family_credit=0,
        workflow_qualification=Q, source_review_qualification=SOURCE_REVIEW, paper_role_coverage=copy.deepcopy(REMAINING),
        paper_role_qualification={pid: role(pid) for pid in MEMBERS}, source_review_status='complete-frozen-primary-source-census; scoped-original-21-and-234-quantitative-profiles-qualified; author-recipes-open')
    summary.update(current_effective_registry=FOLDER + '/REGISTRY.json', bolt_lmm_workflow_qualification=Q, reviewed_tool_uses=2097,
        pending_tool_use_reviews=654, implementation_status_counts=dict(Counter(t['implementation_status'] for t in inventory)))
    for key in ['scoped', 'upstream', 'including_existing_adapters']: summary['integration_family_counts'][key] += 1
    require(validate(papers, inventory, summary, ledger, registry) == totals(), 'Whole resulting catalog arithmetic differs')
    after = dict(before)
    for i, value in [(0, papers), (1, inventory), (2, summary), (7, ledger)]: after[META[i]] = encoded(value)
    prefix = ('# Current BOLT-LMM quantitative workflow and paper roles\n\n' + NOTICE + '\n\n' + NOTE + '\n\n**Warnings and required actions:** ' + ACTION
        + '\n\nSee [current BOLT-LMM catalog scope](../../bolt-lmm-catalog.md). Earlier notices are retained history.\n\n---\n\n').encode()
    for name in META[3:7]: after[name] = prefix + before[name]
    aside = ('<aside id="bolt-lmm-workflow-notice" class="bolt-lmm-current-notice"><h2>BOLT-LMM quantitative association available</h2>'
        '<p>P116 reports 2.1 in supporting software lists; P136 reports 2.3.4 in a supporting paragraph. P132 edition is unreported. Exact flags remain unreported.</p>'
        '<p><a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/bolt-lmm-workflows.md">Setup and commands</a></p>'
        '<div data-current-actions class="bolt-lmm-current-actions"><strong>Warnings and required actions</strong><ul>'
        '<li>Missing, forbidden or unsupported prerequisites: <strong>SKIP3/exit3</strong>. Skip dependent analysis; separately supply the exact permitted Linux runtime. Select <code>gnu-openblas-source</code> for 2.3.4.</li>'
        '<li>Data, capacity, integrity or numerical failure: <strong>FAIL2/exit2</strong>. No completed prefix or silent PLINK fallback; read WARNINGS.md and FAILURE.json, diagnose and retry new paths.</li></ul></div>'
        '<details><summary>Scope, validation and remaining work</summary><p>' + html.escape(NOTICE) + '</p><p>' + html.escape(NOTE) + '</p><p>' + html.escape(ACTION) + '</p></details></aside>')
    style = ('<style id="bolt-lmm-current-style">.bolt-lmm-current-notice,#bolt-lmm-history{box-sizing:border-box;max-width:1100px;width:calc(100% - 2rem);margin:1rem auto;padding:1rem;border:1px solid var(--border,#8798a0);border-radius:.6rem;overflow-wrap:anywhere}.bolt-lmm-current-notice h2{font-size:1.35rem;line-height:1.25;margin-top:0}.bolt-lmm-current-actions{border-left:.25rem solid #b7791f;padding-left:.75rem;margin:1rem 0}.bolt-lmm-current-actions ul{padding-left:1.2rem}.bolt-lmm-current-actions li+li{margin-top:.5rem}</style>')
    for name in META[8:]:
        page = before[name].decode(); require('<body>' in page and 'id="bolt-lmm-workflow-notice"' not in page, 'Repeated or unknown report layout')
        if name == META[8]:
            match = re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)', page, re.S)
            require(match and json.loads(match[2]) == dict(papers=json.loads(before[META[0]]), tools=json.loads(before[META[1]]), summary=json.loads(before[META[2]])), 'Preceding embedded metadata differs')
            payload = json.dumps(dict(papers=papers, tools=inventory, summary=summary), ensure_ascii=False).replace('<', '\\u003c')
            page = page[:match.start(2)] + payload + page[match.end(2):]
        head, body = page.split('<body>', 1); marker = '<site-header root="./"></site-header>'
        require(body.count(marker) == 1 and '</head>' in head, 'Exact site chrome boundary required')
        history, content = body.split(marker, 1); require(history.startswith('<aside') and '<main' not in history, 'Only preceding notices may be collapsed')
        after[name] = (head.replace('</head>', style + '</head>', 1) + '<body>' + aside + '<details id="bolt-lmm-history"><summary>Earlier catalog notices (history)</summary>' + history + '</details>' + marker + content).encode()
    coverage = dict(schema_version=1, tool_id='bolt-lmm', qualification=Q, source_review=SOURCE_REVIEW, scope=NOTE, required_action=ACTION,
        per_paper_roles={pid: role(pid) for pid in MEMBERS}, every_preceding_review_unchanged=True, raw_existing_extraction_fields_unchanged=True,
        unrelated_providers_and_uses_unchanged=True, new_family_credit=1, new_native_family_credit=0, new_primary_review_credit=3,
        recovered_observations=0, whole_bolt_package_admitted=False, author_recipe_reproduced=False, whole_goal_complete=False)
    return after, registry, coverage


def review_compatibility(before, after):
    value = prior.review_compatibility(before, after)
    value.update(tool_ids=['bolt-lmm'], scope='Three complete BOLT-LMM source-role reviews appended; every preceding review and unrelated field preserved.')
    return value


def proof_record():
    return dict(schema_version=1, status='SCOPED_ORIGINAL_BOLT_LMM_QUANTITATIVE_AND_COMPLETE_PRIMARY_ROLES', qualification=Q,
        source_review=SOURCE_REVIEW, source_replay=SOURCE_REPLAY, guide=GUIDE, totals=totals(), new_family_credit=1,
        new_native_family_credit=0, new_primary_review_credit=3, literature_pages_published=False, author_recipe_reproduced=False, whole_goal_complete=False)


def metadata_tests(root):
    value = read(root / TESTS); names = ['tools/literature/bolt_lmm_workflow_catalog.py', 'tools/literature/test_bolt_lmm_workflow_catalog.py']
    require(value['status'] == 'PASSED_BOLT_LMM_METADATA_PRESERVATION_AND_ADMISSION_TESTS' and value['tests'] == 14
        and value['failures'] == value['errors'] == value['skipped'] == 0 and value['source_sha256'] == {n: pin(root / n)['sha256'] for n in names}
        and value['qualifies_original_runtime'] is False, 'Passing source-bound preservation/admission controls required')


def check(root):
    metadata_tests(root); qualified_sources(root, read(root / Q)); before, registry = predecessor(root)
    folder = root / FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n: identity(v) for n, v in before.items()} == baseline['metadata'] and {n: pin(root / n) for n in CODE} == baseline['sources'], 'Bound complete reconstruction/source differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Preceding exact checksums differ')
    after, registry, coverage = transition(root, before, registry, read(root / Q))
    require(all((root / n).read_bytes() == raw for n, raw in after.items()), 'Current catalog differs from exact scoped transition')
    require(read(folder / 'REGISTRY.json') == registry and read(root / COVERAGE) == coverage and read(root / PROOF) == proof_record()
        and read(root / REVIEWS_COMPAT) == review_compatibility(before[META[7]], after[META[7]]), 'Registry/coverage/proof/inverse differs')
    require(read(root / SOURCE_REPLAY)['status'] == 'PASS_COMPLETE_250_XML_BOLT_LMM_SOURCE_REPLAY'
        and read(root / SOURCE_REPLAY)['counts'] == read(root / SOURCE_REVIEW)['counts'], 'Complete primary-source replay proof missing')
    previous = checksums((folder / 'PREVIOUS-SHA256SUMS').read_bytes()); current = checksums((root / DATA / 'SHA256SUMS').read_bytes())
    require(len(previous) == 1006 and len(current) == 1009 and set(current) == set(previous) | {Path(n).name for n in NEW}, 'Complete checksum population differs')
    changed = {Path(n).name for n in META[:7]}
    for name, sha in previous.items():
        old = DATA + '/' + name
        require((identity(before[old])['sha256'] if old in before else pin(root / DATA / name)['sha256']) == sha, 'Preceding checksum cannot reconstruct: ' + name)
        require(name in changed or current[name] == sha, 'Unrelated checksum changed: ' + name)
    verify_sums(root, current); return totals()


def apply(root, private, out, cache):
    require(out.is_relative_to(private) and not out.exists() and {p.name for p in (root / FOLDER).iterdir()} == {'.gitattributes'}, 'New admission/private paths required')
    metadata_tests(root); require(prior.check(root) == prior.totals(), 'Whole live predecessor must verify before mutation')
    q = read(root / Q); qualified_sources(root, q); before, registry = predecessor(root)
    require(all((root / n).read_bytes() == v for n, v in before.items()), 'Whole preceding metadata differs')
    out.mkdir(); replay = source_replay(root, before, cache, out / 'source-replay.json'); (root / SOURCE_REPLAY).write_bytes(encoded(replay))
    after, registry, coverage = transition(root, before, registry, q)
    previous = (root / DATA / 'SHA256SUMS').read_bytes(); sums = checksums(previous); verify_sums(root, sums); folder = root / FOLDER
    (folder / 'PREVIOUS-SHA256SUMS').write_bytes(previous)
    (folder / 'BASELINE.json').write_bytes(encoded(dict(schema_version=1, metadata={n: identity(v) for n, v in before.items()},
        previous_checksums=pin(folder / 'PREVIOUS-SHA256SUMS'), sources={n: pin(root / n) for n in CODE}, duplicate_metadata_archive_created=False)))
    (out / 'PLAN.json').write_bytes(encoded(dict(before={n: identity(v) for n, v in before.items()}, after={n: identity(v) for n, v in after.items()}, totals=totals())))
    for i, (name, raw) in enumerate(after.items()):
        require((root / name).read_bytes() == before[name], 'Concurrent metadata change')
        stage = out / ('stage-' + str(i)); stage.write_bytes(raw); os.replace(stage, root / name)
    for name, value in [(FOLDER + '/REGISTRY.json', registry), (COVERAGE, coverage), (PROOF, proof_record()), (REVIEWS_COMPAT, review_compatibility(before[META[7]], after[META[7]]))]:
        (root / name).write_bytes(encoded(value))
    for name in [n for n in META[:7] if n.startswith(DATA + '/')]+NEW: sums[Path(name).name] = pin(root / name)['sha256']
    newline = '\r\n' if previous.count(b'\n') == previous.count(b'\r\n') else '\n'
    stage = out / 'SHA256SUMS'; stage.write_bytes(''.join(sha + '  ' + name + newline for name, sha in sorted(sums.items())).encode())
    os.replace(stage, root / DATA / 'SHA256SUMS')
    result = check(root)
    (out / 'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ORIGINAL_BOLT_LMM_CATALOG_ADMISSION', totals=result, checksums=len(sums), whole_goal_complete=False)))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--apply', action='store_true'); parser.add_argument('--private', type=Path); parser.add_argument('--out', type=Path); parser.add_argument('--xml-cache', type=Path)
    args = parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache, 'Apply requires private receipts and all250 frozen XMLs')
        value = apply(args.root.resolve(), args.private.resolve(), args.out.resolve(), args.xml_cache.resolve())
    else: value = check(args.root.resolve())
    print(json.dumps(value, indent=2))
