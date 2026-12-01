"""Admit the qualified original grouped scanner and two complete primary reviews.

Reconstruct the exact preceding metadata using its retained transition fixtures.
No duplicate metadata archive, source patch, extra helper credit or paper-version
inference is permitted. All preceding reviews and unrelated uses remain exact.
"""
import argparse
import base64
from collections import Counter
import copy
import gzip
import html
import json
import os
from pathlib import Path
import re

import genomic_shap_workflow_catalog as prior
import clusterbuster_source_audit as source
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import DERIVATIONS, verify_fixed_cohort
from catalog_source_integrity import reverse_delta

ROOT, DATA, META = prior.ROOT, prior.DATA, prior.META
read, pin, identity, encoded, require = prior.read, prior.pin, prior.identity, prior.encoded, prior.require
FOLDER = 'docs/literature/clusterbuster-catalog-admission'
VALIDATION = 'docs/literature/clusterbuster-catalog-validation'
Q = 'docs/literature/clusterbuster-workflow-validation/QUALIFICATION.json'
Q_PIN = dict(bytes=149798, sha256='cfbc18c6079faec5b1d9c37cbc6cf4e96cbef4df9b69f0aca39639d42a6a2c27')
SOURCE_REVIEW = 'docs/literature/clusterbuster-source-audit/SOURCE-REVIEW.json'
SOURCE_REPLAY = VALIDATION + '/SOURCE-REPLAY.json'
TESTS = VALIDATION + '/CATALOG-TESTS.json'
GUIDE = 'docs/clusterbuster-catalog.md'
ENTRY = 'src/main/java/org/jlinalg/cli/ClusterBusterToolsCli.java'
PROFILE = 'CLUSTER_BUSTER_06FEE8B_GNU_STATIC_X64_V1'
COMMIT = '06fee8b987dec6c1202073fa4f6532016138b635'
COVERAGE = DATA + '/clusterbuster-workflow-coverage.json'
PROOF = DATA + '/clusterbuster-workflow-validation.json'
REVIEWS_COMPAT = DATA + '/clusterbuster-reviews-shared-source-compatibility.json'
NEW = [COVERAGE, PROOF, REVIEWS_COMPAT]
MEMBERS = ['P047', 'P061', 'P065']
LARGE = 'complete-64-groups-512-matrices-128-sequences'
CASES = {**{'format-' + str(i): (3, 1, 2) for i in range(6)},
         'comments-unmasked': (3, 1, 2), 'comments-masked': (3, 1, 2),
         'weights-gap-padding': (3, 1, 3), 'genomic-zero': (3, 1, 2),
         'genomic-one': (3, 1, 2), 'no-hits': (2, 1, 2), LARGE: (128, 64, 512)}
NEGATIVES = {**{k: 2 for k in ['whole-sequence-population', 'whole-group-population', 'whole-motif-population',
    'whole-scan-work-population', 'late-empty-sequence', 'original-accepts-incomplete-matrix-prefix',
    'nonfinite-matrix', 'whole-output-row-capacity', 'modified-bound-runtime', 'actual-owned-original-timeout',
    'resealed-native-table', 'resealed-missing-original-sequence', 'candidate-only', 'existing-output']},
    **{k: 3 for k in ['missing-runtime', 'method-substitution', 'missing-fasta', 'unsupported-input-encoding',
                     'unsupported-runtime-profile']}}
NOTE = ('Original unmodified Cluster-Buster grouped-PWM HMM scanning is available through a standalone Java workflow. '
    'Every group is scanned together over all declared sequences; literal first-word names, positional ordinals, omitted no-hit rows and original three-significant-digit printed scores are retained. '
    'The native helpers census complete inputs, retain raw original output and verify derived tables; they do not reimplement the HMM or authenticate captured original outputs. '
    'Windows and Linux each passed 13 complete original comparisons, all fresh original replays and 19 refusal controls, including a complete 64-group/512-matrix/128-sequence case; both opposite-platform native replays passed. '
    'Selected upstream commit 06fee8b is explicit and is not an inferred paper edition. Native helpers earn no extra family credit. '
    'SCENIC+ grouping/DMR preparation, cisTarget enrichment, TF-MoDISco discovery/trimming, BEDTools overlap merging, random backgrounds and complete author recipes remain separate.')
REMAINING = {
    'P047': 'Original grouped-PWM HMM scanner available for complete prepared motif groups and DMR sequences. The paper reports 49,504 PWMs in 8,045 groups; scanner edition and scan options are unreported. Choose and record the selected profile/options explicitly. Author motif grouping, DMR preparation, TF-DMR network edges and complete GRN remain separate.',
    'P061': 'Original grouped-PWM HMM scanner available for complete prepared motif groups and DMR sequences. Scanner edition and scan options are unreported; choose them explicitly. cisTarget NES > 3 is an enrichment rule, not a Cluster-Buster score cutoff; recovery/leading-edge selection, author grouping and complete GRN remain separate.',
    'P065': 'Original scanner available for complete prepared TF-MoDISco .cb patterns and every mutational-step/random sequence using reported -c 0 -m 3. The scanner edition is unreported. Pattern discovery/trimming, BEDTools overlap merging, random-background membership and the unreported standard-deviation convention remain separate; no default is inferred.'}
ACTION = ('Use org.jlinalg.cli.ClusterBusterToolsCli and docs/cluster-buster.md. Prepare the original private runtime separately under the documented upstream installation terms, then bind the exact executable/build record. Analysis never downloads or installs. '
    'Missing, forbidden or unsupported prerequisites/profile/input encoding: SKIP3/exit3; skip dependent assessment and supply the exact supported prerequisite or permitted prepared inputs. '
    'Invalid data, integrity, complete-population capacity, execution, interruption or numerical failure: FAIL2/exit2; no completed prefix. Read WARNINGS.md, FAILURE.json, PROCESS.json and original stderr; diagnose and retry NEW paths. '
    'Require successful --verify; it checks census/tables against captured output without running the HMM. Use --replay-original for fresh whole-group source execution and byte comparison. '
    'Preserve the producing JAR with actual studies. Supply every group, matrix and sequence; never silently rename IDs, zero-fill omitted hits, drop incomplete matrices or substitute invented precision. '
    'Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.')
NOTICE = ('250 frozen papers; 456 labels; 495 providers; 2751 observations; 2091 reviewed uses and 660 pending. '
    'There are 205 scoped families (38 native,167 upstream) and 230 missing labels. '
    'One original Cluster-Buster family and two primary reviews are added; all 2089 earlier reviews and every unrelated use/provider remain unchanged. '
    'Whole-package, author-recipe, whole-paper and whole-goal completion remain open. Earlier notices below are retained history.')
CODE = sorted(set(['tools/literature/clusterbuster_workflow_catalog.py',
    'tools/literature/test_clusterbuster_workflow_catalog.py', GUIDE, TESTS, Q, SOURCE_REVIEW, SOURCE_REPLAY,
    FOLDER + '/.gitattributes', VALIDATION + '/.gitattributes'] + list(read(ROOT / Q)['source_files'])))


def totals():
    value = prior.totals()
    value.update(reviewed_uses=2091, pending_uses=660, scoped_families=205, upstream=167, missing_labels=230)
    return value


def controls(summary):
    require(summary['status'] == 'PASS_COMPLETE_ORIGINAL_CLUSTERBUSTER_WORKFLOW_CONTROLS'
        and summary['source_commit'] == COMMIT and summary['system'] in ['Windows', 'Linux'], 'Original complete scanner controls required')
    require(all(summary[k] is False for k in ['original_source_patched', 'author_recipe_reproduced', 'whole_goal_complete']), 'No patched source or author/full-goal claim')
    cases = summary['cases']
    require(len(cases) == 13 and {c['case']: tuple(c[k] for k in ['complete_sequences', 'complete_groups', 'complete_motifs']) for c in cases} == CASES,
        'Every complete sequence/group/matrix population is required')
    for c in cases:
        require(c['original_comparison'] == 'Every original stdout/stderr byte; no tolerance or normalization'
            and c['native_saved_replay'] == c['fresh_original_replay'] == 'PASS'
            and c['all_input_records_groups_and_matrices_retained'] and not c['biological_dataset']
            and c['fresh_files_compared'] == (194 if c['case'] == LARGE else 5), 'Every original byte, saved/fresh replay and full input population is required')
    for total, field in [('complete_original_bytes_compared', 'original_stdout_stderr_bytes_compared'),
                         ('complete_native_entries_compared', 'native_output_entries_compared'),
                         ('complete_printed_score_ieee_values_compared', 'printed_score_ieee_values_compared')]:
        require(summary[total] == sum(c[field] for c in cases), 'Complete comparison total differs')
    require(summary['complete_original_bytes_compared'] == {'Windows': 525532, 'Linux': 507013}[summary['system']]
        and summary['complete_native_entries_compared'] == 10150 and summary['complete_printed_score_ieee_values_compared'] == 10048,
        'All original bytes and native printed-score values required')


def negative_controls(value):
    require(value['status'] == 'PASS_REAL_PACKAGED_CLUSTERBUSTER_SKIPS_FAILURES_AND_TAMPER_REFUSALS'
        and value['actual_original_worker_timeout'] and value['all_observed_owned_processes_closed']
        and all(value[k] is False for k in ['original_source_patched', 'author_recipe_reproduced', 'whole_goal_complete']), 'Actual timeout and complete refusals required')
    require(len(value['cases']) == 19 and {x['case'] for x in value['cases']} == set(NEGATIVES), 'All19 distinct refusal controls required')
    for c in value['cases']:
        require(c['expected_exit'] == c['actual_exit'] and c['actual_exit'] == NEGATIVES[c['case']]
            and not c['complete_result_admitted'] and all(not p['same_identity_alive'] for p in c['observed_owned_processes']), 'Failed prefix or live observed worker cannot be admitted')
        if c['saved_verification_refusal']:
            require(c['historical_process_ledger_present'] and not c['original_worker_started'], 'A historical process record is not a fresh worker')
    timeout = next(c for c in value['cases'] if c['case'] == 'actual-owned-original-timeout')
    require(timeout['original_worker_started'] and timeout['observed_owned_processes'], 'A simulated timeout cannot replace the actual owned original worker')


def qualification(q):
    require(q['schema_version'] == 1 and q['status'] == 'PASS_SCOPED_ORIGINAL_CLUSTERBUSTER_WINDOWS_LINUX'
        and q['source_commit'] == 'e7fbe64aa07f47edd74c609df9d190899944066c', 'Exact published scanner qualification required')
    require(all(q[k] is False for k in ['original_source_patched', 'original_hmm_reimplemented_in_java',
        'whole_clusterbuster_package_admitted', 'biological_dataset_validated', 'author_recipe_reproduced', 'whole_goal_complete',
        'upstream_cpp_source_published', 'upstream_cpp_binary_published', 'local_wsl_created_or_enabled'])
        and q['new_catalog_family_credit'] == 0, 'No algorithm patch, extra prior family credit, source redistribution or author/full-goal claim')
    tests = dict(tests=16, failures=0, errors=0, skipped=0)
    require(q['local_windows']['tests'] == tests and q['github_ci']['linux_native_tests'] == tests, 'Complete16-test native suites required on both platforms')
    controls(q['local_windows']['original_controls']); negative_controls(q['local_windows']['negative_controls'])
    ci = q['github_ci']
    names = {'native', 'original (windows-2025)', 'original (ubuntu-24.04)',
             'portable (ubuntu-24.04, windows-2025)', 'portable (windows-2025, ubuntu-24.04)'}
    require(ci['run'] == 46654393560 and ci['conclusion'] == 'success' and len(ci['jobs']) == 5
        and {j['name'] for j in ci['jobs']} == names and all(j['conclusion'] == 'success' for j in ci['jobs']), 'Every declared CI job must pass')
    profiles = ci['original_profiles']
    require(len(profiles) == 2 and {p['summary']['system'] for p in profiles} == {'Windows', 'Linux'}, 'Both original platform profiles required')
    for p in profiles:
        s, build = p['summary'], p['build']
        controls(s); negative_controls(p['negative_controls'])
        require(s['producing_jar'] == q['local_windows']['producing_jar'] and build['source_commit'] == COMMIT
            and build['profile'] == PROFILE and build['system'] == s['system'] and build['binary'] == s['original_binary']
            and all(build[k] is False for k in ['source_patched', 'algorithm_modified', 'author_build_reproduced', 'binary_redistribution_authorized_by_this_record']),
            'Original unmodified source, explicit runtime profile and producing JAR required')
        require(len(build['source_files']) == 14 and all(re.fullmatch('[0-9a-f]{64}', f['sha256']) for f in build['source_files'].values()), 'Whole original source-file population required')
        executions = p['original_executions_and_fresh_replays']
        require(len(executions) == 13 and {x['case'] for x in executions} == set(CASES), 'Every complete original execution required')
        for e in executions:
            seqs, groups, motifs = CASES[e['case']]
            execution, replay = e['original_execution'], e['fresh_original_replay']
            require(execution['status'] == 'COMPLETE_ORIGINAL_CLUSTERBUSTER_BATCH'
                and execution['source_commit'] == COMMIT and execution['profile'] == PROFILE
                and execution['binary'] == build['binary'] and execution['source_system'] == s['system']
                and execution['group_count'] == groups and execution['sequence_count'] == seqs
                and not execution['original_source_patched'] and not execution['author_recipe_reproduced'], 'Every original group and sequence is required')
            expected = {'native/input-census.json', 'native/SUMMARY.json'}
            expected |= {f'source/group-{i}/worker/{name}.log' for i in range(groups) for name in ['stdout', 'stderr']}
            expected |= {f'native/group-{i}.json' for i in range(groups)}
            require(replay['status'] == 'PASS_FRESH_COMPLETE_ORIGINAL_CLUSTERBUSTER_REPLAY' and replay['source_reexecuted']
                and len(replay['complete_files_compared']) == len(expected) and set(replay['complete_files_compared']) == expected,
                'Every fresh original and native file must be compared')
    portable = ci['opposite_platform_saved_verification']
    require(len(portable) == 2 and {(p['result']['producer'], p['result']['consumer']) for p in portable}
        == {('windows-2025', 'ubuntu-24.04'), ('ubuntu-24.04', 'windows-2025')}, 'Both portable directions required')
    require(all(p['result']['status'] == 'PASS_OPPOSITE_PLATFORM_COMPLETE_CLUSTERBUSTER_NATIVE_REPLAY'
        and tuple(p['result'][k] for k in ['complete_sequences', 'complete_groups', 'complete_motifs']) == CASES[LARGE]
        and p['result']['exit_code'] == 0 and not p['result']['source_reexecuted']
        and not p['result']['original_producer_paths_available'] for p in portable), 'Complete native portable verification must work without original host paths or executable')


def qualified_sources(root, q):
    qualification(q)
    require(pin(root / Q) == Q_PIN, 'Frozen published qualification cannot be refreshed')
    require(all(pin(root / n) == wanted for n, wanted in q['source_files'].items()), 'Qualified numerical/shared source changed')
    require(pin(root / SOURCE_REVIEW) == q['source_audit'], 'Exact whole-source census required')
    native = read(root / 'docs/literature/clusterbuster-workflow-validation/WINDOWS-NATIVE-TESTS.json')
    require(native['tests'] == q['local_windows']['tests'] and native['producing_jar'] == q['local_windows']['producing_jar']
        and len(native['compiled_main_classes_matched_producing_jar']) == 15
        and native['native_test_fixture'] == pin(root / 'src/test/resources/org/jlinalg/omics/clusterbuster/ORIGINAL-REFERENCE.json'), 'Actual Windows native classes/fixture qualification differs')


def predecessor(root):
    """Replay the exact204-family catalog without another duplicate archive."""
    old, registry = prior.predecessor(root)
    prior.qualified_sources(root, read(root / prior.Q)); prior.metadata_tests(root)
    folder = root / prior.FOLDER
    baseline = read(folder / 'BASELINE.json')
    require({n: identity(v) for n, v in old.items()} == baseline['metadata']
        and {n: pin(root / n) for n in prior.CODE} == baseline['sources'], 'Preceding complete reconstruction or source identity differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums']
        and pin(root / prior.prior.FOLDER / 'metadata-before.zip') == baseline['predecessor_archive'], 'Retained preceding checksum/metadata fixture differs')
    before, registry, coverage = prior.transition(root, old, registry, read(root / prior.Q))
    require(read(folder / 'REGISTRY.json') == registry and read(root / prior.COVERAGE) == coverage
        and read(root / prior.PROOF) == prior.proof_record(), 'Previous whole-catalog registry/coverage/proof differs')
    return before, registry


def source_replay(root, before, cache, out):
    """The frozen census is intentionally bound to the pre-admission ledger."""
    require(not out.exists(), 'Fresh labelled pre-admission source view required')
    names = [META[0], META[7], DATA + '/fixed-250-paper-cohort.json.gz',
        'tools/literature/clusterbuster_source_audit.py', 'tools/literature/collect_omics_review.py', 'tools/literature/catalog_fixed_cohort.py']
    names += [d[k] for d in DERIVATIONS for k in ['original', 'derived']]
    for name in names:
        path = out / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(before[name] if name in before else (root / name).read_bytes())
    replay = source.collect(out, cache)
    require(replay == read(root / SOURCE_REVIEW), 'Every frozen XML/context/review must match the pre-admission census exactly')
    return dict(status='PASS_COMPLETE_250_XML_CLUSTERBUSTER_PRE_ADMISSION_SOURCE_REPLAY',
        context='Reconstructed exact204-family predecessor: P061 review present; P047/P065 reviews not yet appended.',
        counts=replay['counts'], preceding_metadata={n: identity(before[n]) for n in [META[0], META[7]]},
        source_census=pin(root / SOURCE_REVIEW), qualification=Q_PIN,
        current_ledger_claimed_as_historical=False, raw_primary_text_published=False, whole_goal_complete=False)


def role(pid):
    return dict(copy.deepcopy(source.ROLES[pid]), original_grouped_scanner_available=True, native_hmm_available=False,
        primary_paragraph_sha256=source.CONTEXTS[(pid, source.ROLES[pid]['index'])],
        supporting_paragraphs=[dict(paragraph_index=index, paragraph_sha256=sha) for (paper, index), sha in source.CONTEXTS.items()
                              if paper == pid and index != source.ROLES[pid]['index']],
        selected_profile=PROFILE, selected_source_commit=COMMIT, selected_profile_requires_explicit_user_choice=True,
        qualification=Q, exact_author_recipe_qualified=False, whole_paper_reproduced=False, remaining_scope=REMAINING[pid])


def transition(root, before, registry, q):
    qualification(q)
    audit = read(root / SOURCE_REVIEW)
    require(audit['paper_roles'] == source.ROLES and audit['counts'] == dict(papers=250, relevant_papers=3,
        paragraph_contexts=6, named_mentions=8, remaining_text_contexts=3, attribute_contexts=2,
        new_primary_reviews=2, existing_primary_reviews_preserved=1), 'Complete primary role census required')
    papers, inventory, summary, ledger = [json.loads(before[META[i]]) for i in [0, 1, 2, 7]]
    verify_fixed_cohort(root, root / DATA, papers)
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), 'Exact204-family predecessor required')
    registry = copy.deepcopy(registry)
    old_reviews = copy.deepcopy(ledger['reviews'])
    require([r for r in old_reviews if r['tool_id'] == 'clusterbuster'] == audit['existing_reviews_preserved'], 'Existing P061 primary review differs')
    for review in audit['proposed_new_reviews']:
        paper = next(p for p in papers if p['pmcid'] == review['pmcid'])
        use = next(u for u in paper['tools'] if u['tool_id'] == 'clusterbuster')
        anchor = audit['anchors'][paper['paper_id']]
        require(use['evidence_paragraph_sha256'] == anchor['paragraph_sha256'] == review['evidence_paragraph_sha256']
            and use['evidence_paragraph_index'] == anchor['paragraph_index'] and review['doi'] == paper['doi']
            and use['version_reported_near_name'] is None, 'Original raw source anchor/version differs')
        use.update(use_summary=review['use_summary'], implementation_scope_note=review['implementation_scope_note'],
            supporting_evidence=copy.deepcopy(review['supporting_evidence']),
            review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',
            evidence_selection='individually-reviewed-complete-named-context-census')
        ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-2] == old_reviews and len(ledger['reviews']) == 2091, 'Only two primary reviews may be appended')
    for pid in MEMBERS:
        paper = next(p for p in papers if p['paper_id'] == pid)
        use = next(u for u in paper['tools'] if u['tool_id'] == 'clusterbuster')
        require(use['version_reported_near_name'] is None, 'Paper edition must stay unreported')
        use['source_role_qualification'] = role(pid)
    definition = next(t for t in registry if t['id'] == 'clusterbuster')
    require(definition['current_coverage'] == 'missing' and definition['existing_source'] is None, 'Preceding missing provider required')
    definition.update(current_coverage='upstream-adapter-validated', existing_source=ENTRY, coverage_note=NOTE)
    tool = next(t for t in inventory if t['id'] == 'clusterbuster')
    require(tool['implementation_status'] == 'missing' and tool['papers'] == MEMBERS, 'Original three-paper membership required')
    tool.update(copy.deepcopy(definition), implementation_status='upstream-adapter-validated', implementation_source=ENTRY,
        implementation_scope=NOTE, validation_note=NOTE, workflow_qualification=Q, source_review_qualification=SOURCE_REVIEW,
        paper_role_coverage=copy.deepcopy(REMAINING), paper_role_qualification={pid: role(pid) for pid in MEMBERS},
        source_review_status='complete-frozen-primary-source-census; original-grouped-scanner-qualified; downstream-and-author-recipes-open')
    summary.update(current_effective_registry=FOLDER + '/REGISTRY.json', clusterbuster_workflow_qualification=Q,
        reviewed_tool_uses=2091, pending_tool_use_reviews=660, implementation_status_counts=dict(Counter(t['implementation_status'] for t in inventory)))
    for key in ['scoped', 'upstream', 'including_existing_adapters']:
        summary['integration_family_counts'][key] += 1
    require(validate(papers, inventory, summary, ledger, registry) == totals(), 'Whole resulting population arithmetic differs')
    after = dict(before)
    for i, value in [(0, papers), (1, inventory), (2, summary), (7, ledger)]:
        after[META[i]] = encoded(value)
    prefix = ('# Current original Cluster-Buster workflow and paper roles\n\n' + NOTICE + '\n\n' + NOTE
        + '\n\n**Warnings and required actions:** ' + ACTION
        + '\n\nSee [current Cluster-Buster catalog scope](../../clusterbuster-catalog.md). Earlier notices are retained history.\n\n---\n\n').encode()
    for name in META[3:7]:
        after[name] = prefix + before[name]
    aside = ('<aside id="clusterbuster-workflow-notice" class="clusterbuster-current-notice"><h2>Cluster-Buster grouped scanning available</h2>'
        '<p>P047/P061 use grouped motifs over DMRs. P065 reports -c 0 -m 3. Supply complete prepared inputs and choose the original runtime profile explicitly; complete author analyses remain pending.</p>'
        '<p><a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/cluster-buster.md">Setup and commands</a></p>'
        '<div data-current-actions class="clusterbuster-current-actions"><strong>Warnings and required actions</strong><ul>'
        '<li>Missing, forbidden or unsupported prerequisites: <strong>SKIP3/exit3</strong>. Skip dependent assessment and supply the permitted exact runtime/inputs.</li>'
        '<li>Data, integrity, capacity or execution failure: <strong>FAIL2/exit2</strong>. No completed prefix; read WARNINGS.md and FAILURE.json, diagnose and retry new paths.</li></ul></div>'
        '<details><summary>Scope, validation and remaining work</summary><p>' + html.escape(NOTICE) + '</p><p>' + html.escape(NOTE)
        + '</p><p>' + html.escape(ACTION) + '</p></details></aside>')
    style = ('<style id="clusterbuster-current-style">.clusterbuster-current-notice,#clusterbuster-history{box-sizing:border-box;max-width:1100px;width:calc(100% - 2rem);margin:1rem auto;padding:1rem;border:1px solid var(--border,#8798a0);border-radius:.6rem;overflow-wrap:anywhere}'
        '.clusterbuster-current-notice h2{font-size:1.35rem;line-height:1.25;margin-top:0}.clusterbuster-current-notice p{margin:.6rem 0}.clusterbuster-current-actions{border-left:.25rem solid #b7791f;padding-left:.75rem;margin:1rem 0}.clusterbuster-current-actions ul{padding-left:1.2rem;margin:.5rem 0}.clusterbuster-current-actions li+li{margin-top:.5rem}'
        '@media(max-width:600px){body :not(pre)>code{overflow-wrap:anywhere;word-break:break-word;white-space:normal}}</style>')
    for name in META[8:]:
        page = before[name].decode()
        require('<body>' in page and 'id="clusterbuster-workflow-notice"' not in page, 'Repeated/unknown report layout')
        if name == META[8]:
            match = re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)', page, re.S)
            require(match and json.loads(match[2]) == dict(papers=json.loads(before[META[0]]), tools=json.loads(before[META[1]]), summary=json.loads(before[META[2]])), 'Embedded preceding metadata differs')
            payload = json.dumps(dict(papers=papers, tools=inventory, summary=summary), ensure_ascii=False).replace('<', '\\u003c')
            page = page[:match.start(2)] + payload + page[match.end(2):]
        head, body = page.split('<body>', 1)
        marker = '<site-header root="./"></site-header>'
        require(body.count(marker) == 1 and '</head>' in head, 'Exact site chrome boundary required')
        history, content = body.split(marker, 1)
        require(history.startswith('<aside') and '<main' not in history, 'Only preceding notices may be collapsed')
        head = head.replace('</head>', style + '</head>', 1)
        after[name] = (head + '<body>' + aside + '<details id="clusterbuster-history"><summary>Earlier catalog notices (history)</summary>'
            + history + '</details>' + marker + content).encode()
    coverage = dict(schema_version=1, tool_id='clusterbuster', qualification=Q, source_review=SOURCE_REVIEW,
        scope=NOTE, required_action=ACTION, per_paper_roles={pid: role(pid) for pid in MEMBERS},
        every_preceding_review_unchanged=True, raw_existing_extraction_fields_unchanged=True,
        unrelated_providers_and_uses_unchanged=True, new_family_credit=1, new_native_family_credit=0,
        new_primary_review_credit=2, recovered_observations=0, whole_clusterbuster_package_admitted=False,
        author_recipe_reproduced=False, whole_goal_complete=False)
    return after, registry, coverage


def review_compatibility(before, after):
    old, new = json.loads(before), json.loads(after)
    require(new['reviews'][:-2] == old['reviews'] and len(new['reviews']) == len(old['reviews']) + 2
        and {k: v for k, v in old.items() if k != 'reviews'} == {k: v for k, v in new.items() if k != 'reviews'}, 'Only two primary reviews may be appended')
    left, right = before.splitlines(keepends=True), after.splitlines(keepends=True)
    start = 0
    while start < min(len(left), len(right)) and left[start] == right[start]:
        start += 1
    suffix = 0
    while suffix < min(len(left), len(right)) - start and left[-suffix - 1] == right[-suffix - 1]:
        suffix += 1
    old_end, new_end = len(left) - suffix, len(right) - suffix
    raw = b''.join(left[start:old_end])
    edit = dict(after_start_line=start, after_end_line=new_end, after_chunk_sha256=identity(b''.join(right[start:new_end]))['sha256'],
        before_bytes=len(raw), before_chunk_sha256=identity(raw)['sha256'], before_gzip_base64=base64.b64encode(gzip.compress(raw, mtime=0)).decode())
    row = dict(path=META[7], before_bytes=len(before), before_sha256=identity(before)['sha256'], after_sha256=identity(after)['sha256'], edits=[edit])
    require(reverse_delta(after, row) == before, 'Exact prior ledger bytes cannot reconstruct')
    return dict(schema_version=1, status='passed-dispatch-catalog-only-source-deltas', tool_ids=['clusterbuster'],
        scope='Two primary Cluster-Buster reviews appended; every preceding review and unrelated field preserved.', paths=[row])


def proof_record():
    return dict(schema_version=1, status='SCOPED_ORIGINAL_CLUSTERBUSTER_AND_COMPLETE_PRIMARY_ROLES', qualification=Q,
        source_review=SOURCE_REVIEW, source_replay=SOURCE_REPLAY, guide=GUIDE, totals=totals(), new_family_credit=1, new_native_family_credit=0,
        new_primary_review_credit=2, literature_pages_published=False, author_recipe_reproduced=False, whole_goal_complete=False)


def metadata_tests(root):
    r = read(root / TESTS)
    names = ['tools/literature/clusterbuster_workflow_catalog.py', 'tools/literature/test_clusterbuster_workflow_catalog.py']
    require(r['status'] == 'PASSED_CLUSTERBUSTER_METADATA_PRESERVATION_AND_ADMISSION_TESTS'
        and r['tests'] == 13 and r['failures'] == r['errors'] == r['skipped'] == 0
        and r['source_sha256'] == {n: pin(root / n)['sha256'] for n in names}
        and not r['qualifies_original_runtime'], 'Passing bound preservation/admission mutation controls required')


def check(root):
    metadata_tests(root); qualified_sources(root, read(root / Q))
    before, registry = predecessor(root)
    folder = root / FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n: identity(v) for n, v in before.items()} == baseline['metadata']
        and {n: pin(root / n) for n in CODE} == baseline['sources'], 'Bound whole-catalog reconstruction/source differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Previous exact checksums differ')
    after, registry, coverage = transition(root, before, registry, read(root / Q))
    require(all((root / n).read_bytes() == raw for n, raw in after.items()), 'Catalog differs from the exact scoped transition')
    require(read(folder / 'REGISTRY.json') == registry and read(root / COVERAGE) == coverage
        and read(root / PROOF) == proof_record() and read(root / REVIEWS_COMPAT) == review_compatibility(before[META[7]], after[META[7]]), 'Registry, coverage, proof or exact review delta differs')
    previous = checksums((folder / 'PREVIOUS-SHA256SUMS').read_bytes())
    current = checksums((root / DATA / 'SHA256SUMS').read_bytes())
    require(len(previous) == 1000 and len(current) == 1003 and set(current) == set(previous) | {Path(n).name for n in NEW}, 'Complete checksum population differs')
    changed = {Path(n).name for n in META[:7]}
    for name, sha in previous.items():
        old = DATA + '/' + name
        require((identity(before[old])['sha256'] if old in before else pin(root / DATA / name)['sha256']) == sha, 'Previous checksum cannot reconstruct: ' + name)
        require(name in changed or current[name] == sha, 'Unrelated checksum changed: ' + name)
    verify_sums(root, current)
    return totals()


def apply(root, private, out, cache):
    require(out.is_relative_to(private) and not out.exists()
        and {p.name for p in (root / FOLDER).iterdir()} == {'.gitattributes'}, 'New admission/private output paths required')
    metadata_tests(root)
    require(prior.check(root) == prior.totals(), 'Whole current predecessor must verify before mutation')
    q = read(root / Q); qualified_sources(root, q)
    before, registry = predecessor(root)
    require(all((root / n).read_bytes() == v for n, v in before.items()), 'Whole preceding metadata differs')
    out.mkdir()
    replay = source_replay(root, before, cache, out / 'pre-admission-source-view')
    (root / SOURCE_REPLAY).write_bytes(encoded(replay))
    after, registry, coverage = transition(root, before, registry, q)
    previous = (root / DATA / 'SHA256SUMS').read_bytes(); sums = checksums(previous); verify_sums(root, sums)
    folder = root / FOLDER
    (folder / 'PREVIOUS-SHA256SUMS').write_bytes(previous)
    (folder / 'BASELINE.json').write_bytes(encoded(dict(schema_version=1, metadata={n: identity(v) for n, v in before.items()},
        previous_checksums=pin(folder / 'PREVIOUS-SHA256SUMS'), sources={n: pin(root / n) for n in CODE}, duplicate_metadata_archive_created=False)))
    (out / 'PLAN.json').write_bytes(encoded(dict(before={n: identity(v) for n, v in before.items()}, after={n: identity(v) for n, v in after.items()}, totals=totals())))
    for i, (name, raw) in enumerate(after.items()):
        require((root / name).read_bytes() == before[name], 'Concurrent metadata change')
        stage = out / ('stage-' + str(i)); stage.write_bytes(raw); os.replace(stage, root / name)
    for name, value in [(FOLDER + '/REGISTRY.json', registry), (COVERAGE, coverage), (PROOF, proof_record()),
                         (REVIEWS_COMPAT, review_compatibility(before[META[7]], after[META[7]]))]:
        (root / name).write_bytes(encoded(value))
    for name in [n for n in META[:7] if n.startswith(DATA + '/')] + NEW:
        sums[Path(name).name] = pin(root / name)['sha256']
    newline = '\r\n' if previous.count(b'\n') == previous.count(b'\r\n') else '\n'
    stage = out / 'SHA256SUMS'; stage.write_bytes(''.join(sha + '  ' + name + newline for name, sha in sorted(sums.items())).encode())
    os.replace(stage, root / DATA / 'SHA256SUMS')
    value = check(root)
    (out / 'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ORIGINAL_CLUSTERBUSTER_CATALOG_ADMISSION', totals=value, checksums=len(sums), whole_goal_complete=False)))
    return value


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT); parser.add_argument('--apply', action='store_true')
    parser.add_argument('--private', type=Path); parser.add_argument('--out', type=Path); parser.add_argument('--xml-cache', type=Path)
    args = parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache, 'Apply requires private receipts and all250 frozen XMLs')
        value = apply(args.root.resolve(), args.private.resolve(), args.out.resolve(), args.xml_cache.resolve())
    else:
        value = check(args.root.resolve())
    print(json.dumps(value, indent=2))
