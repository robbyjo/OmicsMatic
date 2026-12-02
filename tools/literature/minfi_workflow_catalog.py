"""Admit one qualified minfi1.40 family and three source-bound primary reviews.

Preserve every earlier review, raw reported or unreported edition, fixed paper and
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

import bolt_lmm_workflow_catalog as prior
from minfi140 import source_audit as source
from minfi140.qualification import check_complete_controls
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort

ROOT, DATA, META = prior.ROOT, prior.DATA, prior.META
read, pin, identity, encoded, require = prior.read, prior.pin, prior.identity, prior.encoded, prior.require
FOLDER = 'docs/literature/minfi-catalog-admission'
VALIDATION = 'docs/literature/minfi-catalog-validation'
Q = 'docs/literature/minfi140-runtime-validation/QUALIFICATION.json'
Q_PIN = {'bytes': 394669, 'sha256': '4ade6c9d73e0466e0eb4f5414d3445f1c321d11fa2b850057bb2d8f1fe8854c8'}
SOURCE_REVIEW = 'docs/literature/minfi140-source-audit/SOURCE-REVIEW.json'
SOURCE_REPLAY, TESTS = VALIDATION + '/SOURCE-REPLAY.json', VALIDATION + '/CATALOG-TESTS.json'
GUIDE = 'docs/minfi-catalog.md'
ENTRY = 'src/main/java/org/jlinalg/cli/MinfiToolsCli.java'
OLD_ENTRY = None
COVERAGE, PROOF, REVIEWS_COMPAT = [DATA + '/minfi-workflow-' + n + '.json' for n in ['coverage', 'validation', 'reviews-shared-source-compatibility']]
NEW = [COVERAGE, PROOF, REVIEWS_COMPAT]
MEMBERS = ['P086', 'P173', 'P185']
PRODUCER = {'bytes': 245707616, 'sha256': 'bb803103b13965660e0c9e6e1c6fecbd70a52c580b85af9041607f29681d82bb'}
PROVIDER_PROFILE = 'exact-original-minfi140-preprocessCore156-supported-serial-v2'
NOTE = ('Original minfi1.40 methylation-array preprocessing is available through a standalone Java workflow. '
    'All six explicit original default profiles run on whole paired-IDAT cohorts: raw, Noob, Illumina-control, quantile, functional and Noob-then-quantile. '
    'The complete six-array450K and three-arrayEPIC original controls require24 original production/replay jobs and every exported assay cell; no successful prefix is admitted. '
    'The unchanged preprocessCore1.56 source uses its maintainer-supported serial build after the original threaded provider failed; this is an explicit new-analysis choice, not inferred historical build flags. '
    'Native Java audits complete axes, population and missing/nonfinite markers and all available source accessors; it does not independently refit normalization or decode IDAT probe mapping. '
    'P086 reports1.40.0/Noob; P173 and P185 editions/options remain unreported. One upstream family and three source-role reviews add no helper/native family credit. '
    'Author-specific QC recipes, whole-package functionality and biological reproduction remain open.')
REMAINING = {pid: source.ROLES[pid]['implementation_scope_note'] for pid in MEMBERS}
ACTION = ('Use org.jlinalg.cli.MinfiToolsCli and docs/minfi-preprocessing.md. Analysis never downloads or installs. Separately prepare an exact allowed Linux Docker/Python3.12 original1.40 provider using a NEW private runtime path and the explicit supported serial dependency build. '
    'Missing, forbidden or unsupported prerequisites/profile: SKIP3/exit3; skip dependent analysis and supply the named exact prerequisite or retain the skip. '
    'Invalid data, integrity, whole-cohort capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Read outer WARNINGS.md/FAILURE.json, session/ORIGINAL-WARNINGS.txt and original-preprocessing.stderr; correct the cause using NEW paths. '
    'The original Noob-to-quantile chain warns preprocessQuantile has only been tested with preprocessRaw; its execution pass does not validate statistical suitability or infer the author chain. Review method choice. Review original embedded-NUL IDAT and inferred-sex warnings and per-assay NA/NaN/Inf counts before downstream inference. No source warning/value is repaired. '
    'Portable --verify requires the identical producing JAR; --replay-original executes the complete captured cohort again. Saved hashes are integrity checks, not execution authentication. '
    'No silent edition/provider fallback, source patch, sample/probe or PC reduction, sex override or historical author-recipe inference. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.')
NOTICE = ('250 frozen papers;456 labels;495 providers;2751 observations;2100 reviewed uses and651 pending. '
    'There are208 scoped families (38 native,170 upstream) and229 missing labels. One minfi upstream family and three primary source-role reviews are appended; '
    'all2097 earlier reviews and every unrelated provider/use remain unchanged. No helper/native, label or observation credit. Whole-goal completion remains open.')
CODE = sorted(set(['tools/literature/minfi_workflow_catalog.py', 'tools/literature/test_minfi_workflow_catalog.py',
    'tools/literature/minfi140/check_catalog_ui.cjs', 'tools/literature/minfi140/qualification.py', 'tools/literature/minfi140/collect_qualification.py', GUIDE, TESTS, Q, SOURCE_REVIEW, SOURCE_REPLAY,
    FOLDER + '/.gitattributes', VALIDATION + '/.gitattributes'] + list(read(ROOT / Q)['source_files'])))


def totals():
    value = prior.totals()
    value.update(reviewed_uses=2100, pending_uses=651, scoped_families=208, upstream=170, missing_labels=229)
    return value


def qualification(q):
    require(q['schema_version'] == 1 and q['status'] == 'QUALIFIED_SCOPED_ORIGINAL_MINFI140_FULL_DEFAULT_PREPROCESSING', 'Complete published minfi qualification required')
    require(q['source_commit'] == '0fdebb906880f1ccc4a70fccea593cb7bfd49d30' and q['qualification_is_not_execution_authentication'], 'Exact source and integrity scope required')
    for key in ['local_wsl_created_or_enabled', 'original_source_patched', 'runtime_payload_or_participant_data_bundled', 'entire_upstream_command_surface_qualified', 'native_reimplements_normalization_fit', 'author_recipe_reproduced', 'biological_dataset_validated', 'historical_author_build_flags_inferred', 'whole_goal_complete']:
        require(q[key] is False, 'Unsupported scope claim: ' + key)
    require(q['new_catalog_family_credit'] == q['new_primary_reviews_admitted'] == 0, 'Scientific qualification earns no independent catalog credit')
    ci=q['github_ci']
    require(ci['run'] == 46816450796 and ci['source_commit'] == q['source_commit'] and ci['conclusion'] == 'success' and ci['job'] == 143239167122, 'Exact terminal successful original CI required')
    require(q['totals'] == check_complete_controls(q['complete_control_results']), 'Every complete graph/cell/replay required')
    runtime=q['actual_runtime_setup']; require(runtime['provider_profile'] == PROVIDER_PROFILE and runtime['original_R'] == '4.1.3' and runtime['original_minfi'] == '1.40.0', 'Exact original serial provider required')
    require(runtime['source_or_namespace_modified'] is False and runtime['host_R_libraries_modified'] is False and runtime['whole_goal_complete'] is False, 'Original private runtime scope required')
    require(runtime['preprocessCore_serial_source'] == read(ROOT/'tools/literature/minfi140/RUNTIME-BASE.json')['serial_dependency'], 'Unchanged original dependency source and supported configure flag required')
    require(q['producing_jar'] == PRODUCER and len(q['compiled_Minfi_classes']) == 9 and len(q['embedded_bridge_resources']) == 8, 'Actual original Linux JAR and complete classes/resources required')
    require(q['junit'] == dict(tests=9,failures=0,errors=0,skipped=0) and q['native_matrix_contracts'] == 12 and q['public_link_policy_contracts'] == 9, 'All development checks required')
    require(q['portable_actual_jar_verifications'] == 12 and q['original_execution_and_replay_commands'] == 24, 'All actual packaged commands required')
    require(q['retained_failed_threaded_attempt'] == 'docs/literature/minfi140-runtime-validation/FAILED-ATTEMPT-4.json', 'Prior actual failure must remain explicit')


def qualified_sources(root, q):
    qualification(q)
    require(pin(root/Q) == Q_PIN and all(pin(root/n) == wanted for n,wanted in (q['source_files'] | q['qualification_reviewers']).items()), 'Frozen qualification and complete producing/reviewer source set must remain unchanged')
    require(read(root/SOURCE_REVIEW)['paper_roles'] == source.ROLES and read(root/SOURCE_REVIEW)['counts'] == dict(papers=250,relevant_primary_use_papers=3,paragraph_contexts=4,named_mentions=4,remaining_text_contexts=4,attribute_contexts=2,primary_review_candidates=3), 'Complete250-source role census required')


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
    result = dict(status='PASS_COMPLETE_250_XML_MINFI_SOURCE_REPLAY', counts=replay['counts'], source_census=pin(root / SOURCE_REVIEW), qualification=Q_PIN,
        preceding_metadata={n: identity(before[n]) for n in [META[0], META[7]]}, review_ledger_read_by_census=False, raw_primary_text_published=False, whole_goal_complete=False)
    out.write_bytes(encoded(result)); return result


def role(pid):
    reported=source.ROLES[pid]['reported_version']
    return dict(copy.deepcopy(source.ROLES[pid]), raw_version_reported_near_name=reported,
        primary_paragraph_sha256=source.CONTEXTS[(pid,source.ROLES[pid]['index'])],
        available_runtime_profiles={'1.40.0':PROVIDER_PROFILE},selected_runtime_edition=reported,
        reported_edition_available_in_qualified_workflow=reported is not None,
        new_analysis_profile_requires_explicit_choice=True,historical_author_runtime_authenticated=False,
        historical_author_build_flags_inferred=False,qualification=Q,exact_author_recipe_qualified=False,
        whole_paper_reproduced=False,remaining_scope=REMAINING[pid])


def transition(root, before, registry, q):
    qualification(q); audit = read(root / SOURCE_REVIEW)
    papers, inventory, summary, ledger = [json.loads(before[META[i]]) for i in [0, 1, 2, 7]]
    verify_fixed_cohort(root, root / DATA, papers)
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), 'Exact207-family predecessor required')
    registry = copy.deepcopy(registry); old_reviews = copy.deepcopy(ledger['reviews'])
    require(not any(r['tool_id'] == 'minfi' for r in old_reviews), 'minfi reviews must be new and unique')
    require(len(audit['primary_review_candidates']) == 3, 'Three primary-use candidates required')
    for review in audit['primary_review_candidates']:
        paper = next(p for p in papers if p['pmcid'] == review['pmcid']); pid = paper['paper_id']
        use = next(u for u in paper['tools'] if u['tool_id'] == 'minfi'); anchor = audit['anchors'][pid]
        require(use['evidence_paragraph_sha256'] == review['evidence_paragraph_sha256'] == anchor['paragraph_sha256']
            and use['evidence_paragraph_index'] == anchor['paragraph_index']
            and use['version_reported_near_name'] == anchor['reported_version'] == source.ROLES[pid]['reported_version']
            and review['doi'] == paper['doi'], 'Raw primary anchor/edition differs')
        use.update(use_summary=review['use_summary'], implementation_scope_note=review['implementation_scope_note'],
            supporting_evidence=copy.deepcopy(review['supporting_evidence']), review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',
            evidence_selection='individually-reviewed-complete-named-context-census', source_role_qualification=role(pid))
        ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-3] == old_reviews and len(ledger['reviews']) == 2100, 'Only three complete primary reviews may be appended')
    definition = next(t for t in registry if t['id'] == 'minfi')
    require(definition['current_coverage'] == 'missing' and definition['existing_source'] == OLD_ENTRY, 'Preceding missing workflow required')
    definition.update(current_coverage='upstream-adapter-validated', existing_source=ENTRY, coverage_note=NOTE)
    tool = next(t for t in inventory if t['id'] == 'minfi')
    require(tool['implementation_status'] == 'missing' and tool['papers'] == MEMBERS, 'Original three-paper minfi membership required')
    tool.update(copy.deepcopy(definition), implementation_status='upstream-adapter-validated', implementation_source=ENTRY,
        implementation_scope=NOTE, validation_note=NOTE, native_component_family_credit=0,
        workflow_qualification=Q, source_review_qualification=SOURCE_REVIEW, paper_role_coverage=copy.deepcopy(REMAINING),
        paper_role_qualification={pid: role(pid) for pid in MEMBERS}, source_review_status='complete-frozen-primary-source-census; scoped-original-140-default-preprocessing-qualified; author-recipes-open')
    summary.update(current_effective_registry=FOLDER + '/REGISTRY.json', minfi_workflow_qualification=Q, reviewed_tool_uses=2100,
        pending_tool_use_reviews=651, implementation_status_counts=dict(Counter(t['implementation_status'] for t in inventory)))
    for key in ['scoped', 'upstream', 'including_existing_adapters']: summary['integration_family_counts'][key] += 1
    require(validate(papers, inventory, summary, ledger, registry) == totals(), 'Whole resulting catalog arithmetic differs')
    after = dict(before)
    for i, value in [(0, papers), (1, inventory), (2, summary), (7, ledger)]: after[META[i]] = encoded(value)
    prefix = ('# Current minfi1.40 whole-cohort preprocessing and paper roles\n\n' + NOTICE + '\n\n' + NOTE + '\n\n**Warnings and required actions:** ' + ACTION
        + '\n\nSee [current minfi1.40 catalog scope](../../minfi-catalog.md). Earlier notices are retained history.\n\n---\n\n').encode()
    for name in META[3:7]: after[name] = prefix + before[name]
    aside = ('<aside id="minfi-workflow-notice" class="minfi-current-notice"><h2>minfi1.40 whole-cohort preprocessing available</h2>'
        '<p>P086 reports 1.40.0/Noob; P173 and P185 editions and exact options remain unreported. All author QC recipes remain separate.</p>'
        '<p><a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/minfi-preprocessing.md">Setup and commands</a></p>'
        '<div data-current-actions class="minfi-current-actions"><strong>Warnings and required actions</strong><ul>'
        '<li>Missing, forbidden or unsupported prerequisites: <strong>SKIP3/exit3</strong>. Skip dependent analysis; separately supply the exact permitted Linux runtime. Use the explicit supported serial dependency build in a NEW private runtime.</li>'
        '<li>Data, capacity, integrity or numerical failure: <strong>FAIL2/exit2</strong>. No completed prefix or silent source/provider change; read WARNINGS.md and FAILURE.json, diagnose and retry new paths.</li></ul></div>'
        '<details><summary>Scope, validation and remaining work</summary><p>' + html.escape(NOTICE) + '</p><p>' + html.escape(NOTE) + '</p><p>' + html.escape(ACTION) + '</p></details></aside>')
    style = ('<style id="minfi-current-style">.minfi-current-notice,#minfi-history{box-sizing:border-box;max-width:1100px;width:calc(100% - 2rem);margin:1rem auto;padding:1rem;border:1px solid var(--border,#8798a0);border-radius:.6rem;overflow-wrap:anywhere}.minfi-current-notice h2{font-size:1.35rem;line-height:1.25;margin-top:0}.minfi-current-actions{border-left:.25rem solid #b7791f;padding-left:.75rem;margin:1rem 0}.minfi-current-actions ul{padding-left:1.2rem}.minfi-current-actions li+li{margin-top:.5rem}site-header label>span.skip-link{position:absolute;inset:auto;width:1px;height:1px;padding:0;margin:-1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap;border:0}</style>')
    for name in META[8:]:
        page = before[name].decode(); require('<body>' in page and 'id="minfi-workflow-notice"' not in page, 'Repeated or unknown report layout')
        if name == META[8]:
            match = re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)', page, re.S)
            require(match and json.loads(match[2]) == dict(papers=json.loads(before[META[0]]), tools=json.loads(before[META[1]]), summary=json.loads(before[META[2]])), 'Preceding embedded metadata differs')
            payload = json.dumps(dict(papers=papers, tools=inventory, summary=summary), ensure_ascii=False).replace('<', '\\u003c')
            page = page[:match.start(2)] + payload + page[match.end(2):]
        head, body = page.split('<body>', 1); marker = '<site-header root="./"></site-header>'
        require(body.count(marker) == 1 and '</head>' in head, 'Exact site chrome boundary required')
        history, content = body.split(marker, 1); require(history.startswith('<aside') and '<main' not in history, 'Only preceding notices may be collapsed')
        after[name] = (head.replace('</head>', style + '</head>', 1) + '<body>' + aside + '<details id="minfi-history"><summary>Earlier catalog notices (history)</summary>' + history + '</details>' + marker + content).encode()
    coverage = dict(schema_version=1, tool_id='minfi', qualification=Q, source_review=SOURCE_REVIEW, scope=NOTE, required_action=ACTION,
        per_paper_roles={pid: role(pid) for pid in MEMBERS}, every_preceding_review_unchanged=True, raw_existing_extraction_fields_unchanged=True,
        unrelated_providers_and_uses_unchanged=True, new_family_credit=1, new_native_family_credit=0, new_primary_review_credit=3,
        recovered_observations=0, whole_minfi_package_admitted=False, author_recipe_reproduced=False, whole_goal_complete=False)
    return after, registry, coverage


def review_compatibility(before, after):
    value = prior.review_compatibility(before, after)
    value.update(tool_ids=['minfi'], scope='Three complete minfi1.40 source-role reviews appended; every preceding review and unrelated field preserved.')
    return value


def proof_record():
    return dict(schema_version=1, status='SCOPED_ORIGINAL_MINFI140_PREPROCESSING_AND_COMPLETE_PRIMARY_ROLES', qualification=Q,
        source_review=SOURCE_REVIEW, source_replay=SOURCE_REPLAY, guide=GUIDE, totals=totals(), new_family_credit=1,
        new_native_family_credit=0, new_primary_review_credit=3, literature_pages_published=False, author_recipe_reproduced=False, whole_goal_complete=False)


def metadata_tests(root):
    value = read(root / TESTS); names = ['tools/literature/minfi_workflow_catalog.py', 'tools/literature/test_minfi_workflow_catalog.py']
    require(value['status'] == 'PASSED_MINFI_METADATA_PRESERVATION_AND_ADMISSION_TESTS' and value['tests'] == 14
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
    require(read(root / SOURCE_REPLAY)['status'] == 'PASS_COMPLETE_250_XML_MINFI_SOURCE_REPLAY'
        and read(root / SOURCE_REPLAY)['counts'] == read(root / SOURCE_REVIEW)['counts'], 'Complete primary-source replay proof missing')
    previous = checksums((folder / 'PREVIOUS-SHA256SUMS').read_bytes()); current = checksums((root / DATA / 'SHA256SUMS').read_bytes())
    require(len(previous) == 1009 and len(current) == 1012 and set(current) == set(previous) | {Path(n).name for n in NEW}, 'Complete checksum population differs')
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
    (out / 'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ORIGINAL_MINFI_CATALOG_ADMISSION', totals=result, checksums=len(sums), whole_goal_complete=False)))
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
