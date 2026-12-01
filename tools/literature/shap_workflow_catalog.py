"""Admit the qualified native Tree SHAP component and ten complete source-role reviews.

The complete 203-family predecessor, all 2,079 existing reviews and raw source
fields remain exact. Neural, background, R and wrapper workflows stay pending.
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
import zipfile

import scran_workflow_catalog as prior
import shap_source_audit as source
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from catalog_source_integrity import reverse_delta

ROOT = Path(__file__).resolve().parents[2]
DATA, META = prior.DATA, prior.META
read, pin, identity, encoded, require = prior.read, prior.pin, prior.identity, prior.encoded, prior.require
FOLDER = 'docs/literature/shap-workflow-admission'
VALIDATION = 'docs/literature/shap-catalog-validation'
Q = 'docs/literature/tree-shap-validation/QUALIFICATION.json'
SOURCE_REVIEW = 'docs/literature/shap-source-audit/SOURCE-REVIEW.json'
EXTRACTION = VALIDATION + '/ADDED-OBSERVATIONS.json'
TESTS = VALIDATION + '/CATALOG-TESTS.json'
GUIDE = 'docs/shap-catalog.md'
ENTRY = 'src/main/java/org/jlinalg/cli/TreeShapToolsCli.java'
CORE = 'src/main/java/org/jlinalg/omics/ml/TreeShap.java'
REVIEWS_COMPAT = DATA + '/shap-reviews-shared-source-compatibility.json'
COVERAGE = DATA + '/shap-workflow-coverage.json'
PROOF = DATA + '/shap-workflow-validation.json'
NEW = [REVIEWS_COMPAT, COVERAGE, PROOF]
Q_PIN = {'bytes': 42083, 'sha256': '800226ad5a4381192882ec4c1d66983e528585bd24bc95a8612b104e6406ba29'}
EXTRACTION_SHA = '1a7951bfbcbf1abef2cbd924b70206a43606f2a848fc439e77b28e3d8982e510'
MEMBERS = sorted(source.SHAP_ROLES)
COUNTS = dict(papers=250, relevant_papers=8, shap_method_papers=7, python_or_genomic_shap_papers=6,
              r_kernelshap_method_papers=1, separately_named_packages=3, proposed_reviews=10,
              recovered_shap_observations=4, paragraph_contexts=15, named_mentions=55,
              remaining_text_contexts=9, attribute_contexts=4)
CASES = {'weighted-binary': (97, 1176), 'multiclass': (71, 1080),
         'multioutput-regression': (59, 600), 'repeated-feature': (65, 132), 'stumps': (19, 80),
         'literal-threshold-missing-and-infinity': (8, 36), 'whole-large-forest': (342, 26068)}
NOTE = ('Native Java tree-path-dependent Tree SHAP from complete prepared ensembles, training covers and observations. '
        'All outputs, feature/row positions, original <= routing, explicit float32 casting and NaN/default branches remain. '
        'Nineteen native tests passed on Windows and Linux. Each of four original SHAP0.42.1 reference profiles '
        '(Windows/Linux with sklearn1.2.2/1.3.0) compared all29172 values across661 rows and seven complete synthetic '
        'controls, including the342-row/37-feature forest; all saved replays passed. Every row of the six smaller '
        'controls also passed an independent complete-coalition oracle. The optional fitted-forest exporter preserves '
        'all original prepared tree arrays. Native calculation and portable semantic replay require Java only. '
        'This qualifies one explicit tree-path-dependent component, not an author recipe or the entire SHAP package. '
        'P240 leaves background/perturbation choices unreported. P148 shapmat supplies a background game and has '
        'a reported sklearn1.2.2 versus current wrapper ^1.3.0 discrepancy. Genomic DeepSHAP/fork recipes, '
        'background/interventional attribution, R kernelshap and shap-hypetune remain pending; helpers add no family credit.')
ACTION = ('Use the standalone org.jlinalg.cli.TreeShapToolsCli public entry point and docs/tree-shap.md. '
          'Read WARNINGS.md and FAILURE.json. Missing inputs or unsupported methods/formats: SKIP3/exit3; skip '
          'dependent assessment and supply exact prepared inputs or the appropriate upstream operation. Invalid '
          'data, integrity, capacity, interruption or numerical failure: FAIL2/exit2; no completed result, diagnose '
          'before a NEW output. Require successful --verify, which recomputes every saved value. Do not replace '
          'a requested neural/background/R method with the native path game, infer author options, drop observations '
          'or classes, relabel probabilities, repair IEEE values or refresh old source bindings. Retain the producing '
          'JAR with actual study results. Native execution installs nothing. Keep local WSL disabled. '
          'Cell Ranger/ARC remain excluded and MaxQuant remains skipped/pending.')
NOTICE = ('250 frozen papers;456 labels;495 providers;2751 observations;2089 reviewed uses and662 pending. '
          'There are204 scoped families (38 native,166 upstream) and231 missing labels. This adds one scoped '
          'native Tree SHAP family, seven recovered observations, three separately named pending packages and ten '
          'primary role reviews. Every earlier review and unrelated observation/provider remains unchanged. '
          'Whole-package, author-recipe, whole-paper and whole-goal completion remain open.')
CODE = sorted(set(['tools/literature/shap_workflow_catalog.py', 'tools/literature/test_shap_workflow_catalog.py',
                   Q, SOURCE_REVIEW, EXTRACTION, TESTS, GUIDE, FOLDER + '/.gitattributes',
                   VALIDATION + '/.gitattributes'] + list(read(ROOT / Q)['source_files'])))


def totals():
    return dict(papers=250, named_labels=456, provider_definitions=495, observations=2751,
                reviewed_uses=2089, pending_uses=662, scoped_families=204, native=38,
                upstream=166, missing_labels=231, whole_goal_complete=False)


def comparison(row):
    require(row['status'] == 'PASS_COMPLETE_ORIGINAL_SHAP0421_NATIVE_TREE_PATH_COMPARISONS'
            and row['rows'] == 661 and row['compared_values'] == 29172
            and row['relative_tolerance'] == row['absolute_tolerance'] == 2e-11,
            'Every original comparison value and tolerance is required')
    require(len(row['cases']) == 7 and {c['name']: (c['complete_rows'], c['compared_values']) for c in row['cases']} == CASES
            and all(c['saved_replay'] == 'PASS' for c in row['cases']), 'Complete case populations and saved replay required')
    require(all(row[k] is False for k in ['interventional_qualified', 'deep_explainer_qualified', 'author_recipe_reproduced']),
            'A path-game comparison cannot qualify another operation or an author recipe')


def reference(row, edition, q):
    require(row['status'] == 'COMPLETE_SYNTHETIC_ORIGINAL_SHAP0421_REFERENCES'
            and row['shap_version'] == '0.42.1' and row['sklearn_version'] == edition and row['numpy_version'] == '1.24.4'
            and row['complete_exported_trees_compared'] is True
            and row['prepared_model_exporter_sha256'] == q['source_files']['src/main/resources/org/jlinalg/omics/shap0421/export_prepared_tree.py']['sha256'],
            'Actual original dependency editions and complete exporter comparison required')
    require(len(row['cases']) == 7 and {c['name']: c['rows'] for c in row['cases']} == {k: v[0] for k, v in CASES.items()}
            and all(c['independent_all_coalitions_checked'] is (c['name'] != 'whole-large-forest') for c in row['cases']),
            'Independent complete-coalition controls cannot be replaced by a sample')
    large = next(c for c in row['cases'] if c['name'] == 'whole-large-forest')
    require((large['features'], large['outputs'], large['trees'], large['nodes'], large['depth']) == (37, 2, 31, 2153, 8)
            and row['biological_dataset'] is False and row['author_recipe_reproduced'] is False,
            'The complete large forest is a synthetic software control, not author data')


def qualification(q):
    require(q['status'] == 'PASS_WINDOWS_LINUX_NATIVE_TREE_PATH_DEPENDENT_COMPONENT' and q['github_ci_status'] == 'success',
            'Actual original Windows and Linux qualification required')
    require(all(q[k] is False for k in ['interventional_qualified', 'deep_explainer_qualified', 'r_kernelshap_qualified',
                'author_recipe_reproduced', 'whole_shap_package_admitted', 'whole_goal_complete']) and q['catalog_family_credit'] == 0,
            'Historical component evidence cannot acquire unsupported whole-tool or author claims')
    local = q['local_windows']
    require((local['java_tests'], local['failures'], local['errors']) == (19, 0, 0), 'Actual Windows native tests required')
    comparison(local['packaged_native_comparison']); reference(local['original_reference'], '1.2.2', q)
    ci = q['github_ci']
    require(ci['run'] == 46617534844 and ci['source_commit'] == '80d09c44eb13522f969ce33c83ee13557f95047a'
            and ci['linux_native_java_tests'] == 19 and ci['packaged_jar_shared_between_all_reference_jobs'] is True,
            'Exact successful source-bound run and shared producing JAR required')
    job_names = {'native'} | {f'original-reference ({osname}, {edition})' for osname in ['ubuntu-22.04', 'windows-2025'] for edition in ['1.2.2', '1.3.0']}
    require(len(ci['jobs']) == 5 and {j['name'] for j in ci['jobs']} == job_names and all(j['conclusion'] == 'success' for j in ci['jobs']),
            'Every declared original reference job must pass')
    profiles = ci['complete_original_reference_profiles']; require(len(profiles) == 4, 'All four full reference profiles required')
    expected_artifacts = {f'tree-shap-reference-{osname}-sklearn{edition}-46617534844': edition
                          for osname in ['ubuntu-22.04', 'windows-2025'] for edition in ['1.2.2', '1.3.0']}
    require({p['artifact'] for p in profiles} == set(expected_artifacts), 'No repeated or substituted platform profile')
    for profile in profiles:
        comparison(profile['summary']); reference(profile['original_reference'], expected_artifacts[profile['artifact']], q)


def qualified_sources(root, q):
    qualification(q)
    require(pin(root / Q) == Q_PIN, 'Published historical qualification cannot be refreshed')
    require(all(pin(root / name) == wanted for name, wanted in q['source_files'].items()), 'Qualified scientific source/fixture differs')
    require(pin(root / EXTRACTION)['sha256'] == EXTRACTION_SHA, 'Exact added primary anchor capture differs')


def archived_predecessor(root, before):
    folder = root / prior.FOLDER; baseline = read(folder / 'BASELINE.json')
    require({name: pin(root / name) for name in prior.CODE} == baseline['sources'], 'Previous 203-family source identities differ')
    prior.qualified_sources(root, read(root / prior.Q))
    require(pin(folder / 'metadata-before.zip') == baseline['archive'] and pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'],
            'Whole previous metadata archive differs')
    with zipfile.ZipFile(folder / 'metadata-before.zip') as archive:
        require(set(archive.namelist()) == set(META), 'Whole previous metadata population required')
        older = {name: archive.read(name) for name in META}
    require({name: identity(raw) for name, raw in older.items()} == baseline['metadata'], 'Previous metadata bytes differ')
    registry = prior.archived_predecessor(root, older)
    expected, registry, _ = prior.transition(root, older, registry, read(root / prior.Q))
    require(before == expected and read(folder / 'REGISTRY.json') == registry, 'Exact whole 203-family predecessor differs')
    return registry


def role_coverage(pid, tool):
    return dict(paper_id=pid, source_role=source.SHAP_ROLES[pid]['provider'] if tool == 'shap' else source.NAMED[tool]['role'],
                native_component_available=(tool == 'shap' and pid == 'P240'),
                native_profile_requires_explicit_user_choice=(tool == 'shap' and pid == 'P240'),
                exact_author_recipe_qualified=False, whole_paper_reproduced=False,
                remaining_scope=(source.SHAP_ROLES[pid] if tool == 'shap' else source.NAMED[tool])['implementation_scope_note'])


def transition(root, before, registry, q, audit=None, extraction=None):
    qualification(q)
    audit = read(root / SOURCE_REVIEW) if audit is None else audit
    extraction = read(root / EXTRACTION) if extraction is None else extraction
    require(audit == read(root / SOURCE_REVIEW) and audit['counts'] == COUNTS and audit['paper_roles'] == source.SHAP_ROLES
            and audit['separately_named_packages'] == source.NAMED, 'Exact complete primary source/provider census required')
    require(identity(encoded(extraction))['sha256'] == EXTRACTION_SHA, 'Exact captured seven recovered observations required')
    papers, inventory, summary, ledger = [json.loads(before[META[i]]) for i in [0, 1, 2, 7]]
    registry = copy.deepcopy(registry)
    verify_fixed_cohort(root, root / DATA, papers)
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), 'Exact 203-family predecessor arithmetic differs')
    old_reviews = copy.deepcopy(ledger['reviews'])
    require(len(old_reviews) == 2079 and all(r['tool_id'] not in {'shap', *source.NAMED} for r in old_reviews), 'Earlier review population differs')
    definition = next(d for d in registry if d['id'] == 'shap')
    definition.update(pattern=source.SHAP_PATTERN, current_coverage='native-subset-validated', existing_source=ENTRY, coverage_note=NOTE)
    for name, role in sorted(source.NAMED.items()):
        require(not any(d['id'] == name for d in registry), 'A new provider cannot already have integration credit')
        registry.append(dict(id=name, name=role['name'], pattern=role['pattern'], role=role['role'], current_coverage='missing',
                             existing_source=None, coverage_note=role['implementation_scope_note']))
    definitions = {d['id']: d for d in registry}
    paper_by_id = {p['paper_id']: p for p in papers}
    for row in extraction['observations']:
        pid, tool = row['paper_id'], row['tool_id']; paper = paper_by_id[pid]; anchor = audit['anchors'][pid + '/' + tool]
        require(not any(u['tool_id'] == tool for u in paper['tools']) and row['evidence_paragraph_sha256'] == anchor['paragraph_sha256']
                and row['evidence_paragraph_index'] == anchor['paragraph_index'] and row['evidence_section'] == anchor['section']
                and re.fullmatch(definitions[tool]['pattern'], row['matched_text'], re.I), 'Exact recovered named anchor required')
        use = {k: copy.deepcopy(v) for k, v in row.items() if k != 'paper_id'}
        use.update(tool=definitions[tool]['name'], analysis_role=definitions[tool]['role'], extraction_score=15,
                   usage_context='analysis-method-description', evidence_locator=f"https://pmc.ncbi.nlm.nih.gov/articles/{paper['pmcid']}/ (section: {row['evidence_section']})")
        paper['tools'].append(use)
    for review in audit['proposed_reviews']:
        paper = next(p for p in papers if p['pmcid'] == review['pmcid']); tool = review['tool_id']; pid = paper['paper_id']
        use = next(u for u in paper['tools'] if u['tool_id'] == tool); anchor = audit['anchors'][pid + '/' + tool]
        require(review['doi'] == paper['doi'] and use['evidence_paragraph_index'] == anchor['paragraph_index']
                and review['evidence_paragraph_sha256'] == use['evidence_paragraph_sha256'] == anchor['paragraph_sha256']
                and use['version_reported_near_name'] is None, 'Primary identity, raw anchor or unreported version changed')
        use.update(use_summary=review['use_summary'], implementation_scope_note=review['implementation_scope_note'],
                   supporting_evidence=copy.deepcopy(review['supporting_evidence']),
                   review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',
                   evidence_selection='individually-reviewed-complete-named-context-census', source_role_qualification=role_coverage(pid, tool))
        ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-10] == old_reviews, 'Every preceding review must remain unchanged')
    shap = next(t for t in inventory if t['id'] == 'shap')
    require(shap['implementation_status'] == 'missing' and shap['papers'] == ['P065', 'P148', 'P191'], 'Original SHAP membership differs')
    shap.update(copy.deepcopy(definition), paper_count=7, papers=MEMBERS, implementation_status='native-subset-validated',
                implementation_source=ENTRY, native_helper=CORE, implementation_scope=NOTE, validation_note=NOTE,
                workflow_qualification=Q, source_review_qualification=SOURCE_REVIEW,
                paper_role_qualification={pid: role_coverage(pid, 'shap') for pid in MEMBERS},
                source_review_status='complete-frozen-primary-source-census; native-tree-path-component-qualified; other-operations-and-author-recipes-open')
    for name, role in sorted(source.NAMED.items()):
        inventory.append(dict(copy.deepcopy(definitions[name]), paper_count=1, papers=[role['paper']], implementation_status='missing',
                              implementation_source=None, implementation_scope=role['implementation_scope_note'],
                              validation_note='Primary source role reviewed; corresponding original workflow remains pending.',
                              source_review_qualification=SOURCE_REVIEW, paper_role_qualification={role['paper']: role_coverage(role['paper'], name)}))
    summary.update(distinct_named_tools=456, paper_tool_observations=2751, reviewed_tool_uses=2089, pending_tool_use_reviews=662,
                   current_effective_registry=FOLDER + '/REGISTRY.json', shap_native_qualification=Q)
    summary['implementation_status_counts'] = dict(Counter(t['implementation_status'] for t in inventory))
    for key in ['scoped', 'native', 'including_existing_adapters']:
        summary['integration_family_counts'][key] += 1
    require(validate(papers, inventory, summary, ledger, registry) == totals(), 'Complete transition arithmetic differs')
    after = dict(before)
    for i, value in [(0, papers), (1, inventory), (2, summary), (7, ledger)]:
        after[META[i]] = encoded(value)
    prefix = ('# Current native Tree SHAP and source-provider review\n\n' + NOTICE + '\n\n' + NOTE +
              '\n\n**Warnings and required actions:** ' + ACTION + '\n\nSee [catalog scope](../../shap-catalog.md). Earlier notices remain retained history.\n\n---\n\n').encode()
    for name in META[3:7]:
        after[name] = prefix + before[name]
    aside = '<aside id="shap-workflow-notice"><h2>Native Tree SHAP and reviewed provider roles</h2><p>' + html.escape(NOTICE) + '</p><p>' + html.escape(NOTE) + '</p><p><strong>Warnings and required actions:</strong> ' + html.escape(ACTION) + '</p></aside>'
    for name in META[8:]:
        page = before[name].decode(); require('<body>' in page and 'id="shap-workflow-notice"' not in page, 'Repeated or unrecognized report')
        if name == META[8]:
            match = re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)', page, re.S)
            require(match and json.loads(match[2]) == dict(papers=json.loads(before[META[0]]), tools=json.loads(before[META[1]]), summary=json.loads(before[META[2]])), 'Embedded predecessor differs')
            payload = json.dumps(dict(papers=papers, tools=inventory, summary=summary), ensure_ascii=False).replace('<', '\\u003c')
            page = page[:match.start(2)] + payload + page[match.end(2):]
        after[name] = page.replace('<body>', '<body>' + aside, 1).encode()
    coverage = dict(schema_version=1, tool_id='shap', qualification=Q, source_review=SOURCE_REVIEW,
                    scope=NOTE, required_action=ACTION, new_family_credit=1, new_native_family_credit=1,
                    new_primary_review_credit=10, recovered_observations=7, new_named_pending_packages=sorted(source.NAMED),
                    every_preceding_review_unchanged=True, raw_existing_extraction_fields_unchanged=True,
                    per_paper_roles={key: role_coverage(*key.split('/')) for key in audit['anchors']},
                    whole_shap_package_admitted=False, author_recipe_reproduced=False, whole_goal_complete=False)
    return after, registry, coverage


def review_compatibility(before, after):
    old, new = json.loads(before), json.loads(after)
    require(new['reviews'][:-10] == old['reviews'] and {k: v for k, v in old.items() if k != 'reviews'} == {k: v for k, v in new.items() if k != 'reviews'},
            'Only ten qualified reviews may be appended')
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
    require(reverse_delta(after, row) == before, 'Exact earlier ledger bytes cannot reconstruct')
    return dict(schema_version=1, status='passed-dispatch-catalog-only-source-deltas', tool_ids=['shap', *sorted(source.NAMED)],
                scope='Ten primary reviews appended; every preceding review and unrelated field preserved.', paths=[row])


def proof_record():
    return dict(schema_version=1, status='SCOPED_NATIVE_TREE_SHAP_AND_COMPLETE_PRIMARY_PROVIDER_ROLES', qualification=Q,
                source_review=SOURCE_REVIEW, guide=GUIDE, totals=totals(), new_family_credit=1, new_native_family_credit=1,
                new_primary_review_credit=10, whole_shap_package_admitted=False, author_recipe_reproduced=False,
                literature_pages_published=False, whole_goal_complete=False)


def metadata_tests(root):
    record = read(root / TESTS)
    names = ['tools/literature/shap_workflow_catalog.py', 'tools/literature/test_shap_workflow_catalog.py']
    require(record['status'] == 'PASSED_SYNTHETIC_METADATA_PRESERVATION_TESTS_ONLY' and record['tests'] == 12
            and record['failures'] == record['errors'] == record['skipped'] == 0 and record['qualifies_original_runtime'] is False
            and record['source_sha256'] == {name: pin(root / name)['sha256'] for name in names}, 'Exact passing catalog preservation tests required')


def check(root):
    metadata_tests(root)
    folder = root / FOLDER; baseline = read(folder / 'BASELINE.json')
    require(pin(folder / 'metadata-before.zip') == baseline['archive'] and pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Exact baseline fixture differs')
    require({name: pin(root / name) for name in CODE} == baseline['sources'], 'Qualified source/profile changed')
    qualified_sources(root, read(root / Q))
    with zipfile.ZipFile(folder / 'metadata-before.zip') as archive:
        require(set(archive.namelist()) == set(META), 'Whole metadata baseline population differs')
        before = {name: archive.read(name) for name in META}
    require({name: identity(raw) for name, raw in before.items()} == baseline['metadata'], 'Archived baseline bytes differ')
    registry = archived_predecessor(root, before)
    after, registry, coverage = transition(root, before, registry, read(root / Q))
    require(all((root / name).read_bytes() == raw for name, raw in after.items()), 'Catalog is not the exact qualified transition')
    require(read(folder / 'REGISTRY.json') == registry and read(root / COVERAGE) == coverage and read(root / PROOF) == proof_record(), 'Registry, coverage or proof differs')
    require(read(root / REVIEWS_COMPAT) == review_compatibility(before[META[7]], after[META[7]]), 'Only exact review additions may use compatibility')
    previous = checksums((folder / 'PREVIOUS-SHA256SUMS').read_bytes()); current = checksums((root / DATA / 'SHA256SUMS').read_bytes())
    require(len(previous) == 995 and len(current) == 998 and set(current) == set(previous) | {Path(n).name for n in NEW}, 'Whole checksum population differs')
    changed = {Path(n).name for n in META if n.startswith(DATA + '/')}
    require(all(current[n] == value or n in changed for n, value in previous.items()), 'Unrelated historical checksum changed')
    verify_sums(root, current)
    return totals()


def apply(root, private, out, cache):
    require((not (root / FOLDER).exists() or {p.name for p in (root / FOLDER).iterdir()} == {'.gitattributes'})
            and out.is_relative_to(private) and not out.exists(), 'Require new admission and private receipt paths')
    metadata_tests(root)
    require(source.collect(root, cache) == read(root / SOURCE_REVIEW), 'Complete frozen primary source replay differs')
    require(prior.check(root) == prior.totals(), 'Whole 203-family predecessor must verify before mutation')
    q = read(root / Q); qualified_sources(root, q)
    before = {name: (root / name).read_bytes() for name in META}
    after, registry, coverage = transition(root, before, read(root / prior.FOLDER / 'REGISTRY.json'), q)
    previous = (root / DATA / 'SHA256SUMS').read_bytes(); sums = checksums(previous); verify_sums(root, sums)
    require(all((root / name).is_file() for name in CODE), 'All qualified source and test files required before mutation')
    out.mkdir(); folder = root / FOLDER; folder.mkdir(exist_ok=True)
    with zipfile.ZipFile(folder / 'metadata-before.zip', 'x', zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, raw in before.items():
            archive.writestr(name, raw)
    (folder / 'PREVIOUS-SHA256SUMS').write_bytes(previous)
    (folder / 'BASELINE.json').write_bytes(encoded(dict(schema_version=1, archive=pin(folder / 'metadata-before.zip'),
        previous_checksums=pin(folder / 'PREVIOUS-SHA256SUMS'), metadata={n: identity(v) for n, v in before.items()},
        sources={n: pin(root / n) for n in CODE})))
    (out / 'PLAN.json').write_bytes(encoded(dict(before={n: identity(v) for n, v in before.items()},
        after={n: identity(v) for n, v in after.items()}, totals=totals(), all_preceding_reviews_preserved=True)))
    for i, (name, raw) in enumerate(after.items()):
        require((root / name).read_bytes() == before[name], 'Concurrent metadata mutation')
        stage = out / ('stage-' + str(i)); stage.write_bytes(raw); os.replace(stage, root / name)
    for name, value in [(FOLDER + '/REGISTRY.json', registry), (REVIEWS_COMPAT, review_compatibility(before[META[7]], after[META[7]])),
                        (COVERAGE, coverage), (PROOF, proof_record())]:
        (root / name).write_bytes(encoded(value))
    for name in [n for n in META if n.startswith(DATA + '/')] + NEW:
        sums[Path(name).name] = pin(root / name)['sha256']
    newline = '\r\n' if previous.count(b'\n') == previous.count(b'\r\n') else '\n'
    stage = out / 'SHA256SUMS'; stage.write_bytes(''.join(value + '  ' + name + newline for name, value in sorted(sums.items())).encode())
    os.replace(stage, root / DATA / 'SHA256SUMS')
    result = check(root)
    (out / 'COMPLETED.json').write_bytes(encoded(dict(status='PASS_NATIVE_TREE_SHAP_TEN_PRIMARY_REVIEWS', totals=result, checksums=len(sums), whole_goal_complete=False)))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--private', type=Path); parser.add_argument('--out', type=Path)
    parser.add_argument('--xml-cache', type=Path); parser.add_argument('--apply', action='store_true')
    args = parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache, 'Apply requires private receipts and original complete XML cache')
        value = apply(args.root.resolve(), args.private.resolve(), args.out.resolve(), args.xml_cache.resolve())
    else:
        value = check(args.root.resolve())
    print(json.dumps(value, indent=2))
