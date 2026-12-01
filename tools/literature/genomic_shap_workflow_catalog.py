"""Extend the existing SHAP family with the qualified original genomic workflow.

No new family, observation or review credit. Reconstruct the preceding catalog
from its retained source and archive instead of making another metadata copy.
"""
import argparse
import copy
import html
import json
import math
import os
from pathlib import Path
import re
import zipfile

import shap_workflow_catalog as prior

ROOT, DATA, META = prior.ROOT, prior.DATA, prior.META
read, pin, identity, encoded, require = prior.read, prior.pin, prior.identity, prior.encoded, prior.require
FOLDER = 'docs/literature/genomic-shap-catalog-admission'
VALIDATION = 'docs/literature/genomic-shap-catalog-validation'
Q = 'docs/literature/genomic-deepshap-validation/QUALIFICATION.json'
Q_PIN = dict(bytes=185408, sha256='70199cb3b907d34a74fbccb25b851e267121fedc80b1c9d31b2bb6db2fc4555d')
GUIDE = 'docs/genomic-shap-catalog.md'
TESTS = VALIDATION + '/CATALOG-TESTS.json'
COVERAGE = DATA + '/genomic-shap-workflow-coverage.json'
PROOF = DATA + '/genomic-shap-workflow-validation.json'
NEW = [COVERAGE, PROOF]
ENTRY = 'src/main/java/org/jlinalg/cli/DeepShapToolsCli.java'
CORE = 'src/main/java/org/jlinalg/omics/ml/GenomicDeepShap.java'
FORK = '29d2ffab405619340419fc848de6b53e2ef0f00c'
PROFILE = 'AVANTI_GENOMIC_SHAP_29D2FF_TF114_NUMPY116_V1'
MEMBERS = {'P067': 10, 'P138': 6}
CASES = {'linear-multioutput': (6, 17, 2, 2, 1680, 1632),
         'cnn-complete-1001': (6, 1001, 1, 2, 48072, 96096),
         'p067-complete-ten-folds': (6, 1001, 10, 1, 240360, 48048),
         'p138-complete-six-results': (6, 1001, 6, 2, 288432, 96096)}
CASE_FIELDS = ['complete_rows', 'sequence_length', 'complete_models', 'complete_outputs',
               'complete_original_values_compared', 'complete_native_values_compared']
REMAINING = {
    'P067': 'Original genomic fork workflow available with 100 dinucleotide references per sequence, hypothetical-score projection and all ten model results averaged. Supply complete permitted JSON/HDF5 models and FASTA. Author checkpoints, target/input preparation and a complete author recipe remain unqualified; the selected fork commit and runtime are explicit profiles, not inferred paper versions.',
    'P138': 'Original genomic fork workflow available with 100 dinucleotide references per sequence, hypothetical-score projection and all six results averaged per explicit tissue request. Supply complete permitted models and forward-strand held-out summit FASTA; verify tissue membership externally. Author checkpoints, tissue/summit selection and a complete author recipe remain unqualified; selected commit, seed and runtime are explicit choices.'}
GENOMIC_NOTE = ('Original AvantiShri genomic Deep SHAP fork with 100 repeated dinucleotide shuffles per sequence is available for explicit supported TensorFlow 1.14/Keras 2.2.4 models. '
    'Java creates exact references, projects hypothetical scores and averages every supplied model. Complete sets of ten model results for P067 and six results per tissue for P138 are enforced. '
    'Windows and Linux each passed four complete synthetic neural comparisons (578544 original and 241872 native values), all four fresh original replays, 14 refusal controls and opposite-platform native saved verification. '
    'This adds a second qualified operation to the existing SHAP family, with no new family credit. P003 Akita targets/references, P065 backgrounds of 250 genomic regions, P148 background/shapmat, R kernelshap and shap-hypetune remain pending. No whole author recipe is reproduced.')
NOTE = prior.NOTE.replace('Genomic DeepSHAP/fork recipes, background/interventional attribution, R kernelshap and shap-hypetune remain pending; helpers add no family credit.',
    'Background/interventional attribution, R kernelshap and shap-hypetune remain pending; helpers add no family credit.') + ' ' + GENOMIC_NOTE
ACTION = ('For genomic attribution use org.jlinalg.cli.DeepShapToolsCli and docs/genomic-deep-shap.md. Separately install permitted exact prerequisites and bind the complete private runtime; analysis never downloads or installs. '
    'Read WARNINGS.md, FAILURE.json, source/SOURCE-FAILURE.json, PROCESS.json and stderr. Missing, forbidden or unsupported prerequisites/models/operators: SKIP3/exit3; skip dependent assessment and provide the exact supported profile. '
    'Invalid data, integrity, complete-population capacity, process, interruption or numerical failure: FAIL2/exit2; no completed prefix; diagnose and retry NEW paths. Require successful --verify. Native verification checks references/projection/means from captured original neural outputs; --replay-original reexecutes TensorFlow and compares every numeric-file byte. '
    'Preserve the producing JAR with actual studies. Supply all rows, bases, models and output classes. Do not substitute the native tree game, a different background, a partial model average or repaired scores. Keep local WSL disabled; Cell Ranger/ARC excluded and MaxQuant pending.')
NOTICE = ('250 frozen papers; 456 labels; 495 providers; 2751 observations; 2089 reviewed uses and 662 pending. '
    'There are 204 scoped families (38 native,166 upstream) and 231 missing labels. The existing SHAP family now includes native tree-path attribution and an original genomic workflow for P067/P138. '
    'No family, observation or review count increases. Every one of the 2089 reviews, raw source anchors and unrelated providers/uses remains unchanged. Whole-package, author-recipe, whole-paper and whole-goal completion remain open. Earlier notices below are retained history; current genomic availability is stated here and in the selected paper workflows.')
CODE = sorted(set(['tools/literature/genomic_shap_workflow_catalog.py', 'tools/literature/test_genomic_shap_workflow_catalog.py',
    Q, 'docs/literature/genomic-deepshap-validation/WINDOWS-NATIVE-TESTS.json', GUIDE, TESTS,
    FOLDER + '/.gitattributes', VALIDATION + '/.gitattributes'] + list(read(ROOT / Q)['source_files'])))


def totals():
    return prior.totals()


def qualification(q):
    require(q['status'] == 'PASS_SCOPED_ORIGINAL_GENOMIC_DEEP_SHAP_WINDOWS_LINUX'
        and q['source_commit'] == 'b2ddec269a5ce23065c7f40d1bd69b7eddcb4e8e', 'Exact successful original genomic source required')
    require(all(q[k] is False for k in ['original_fork_patched', 'biological_dataset_validated', 'author_recipe_reproduced',
        'whole_shap_package_admitted', 'whole_goal_complete']) and q['new_catalog_family_credit'] == 0, 'No patched source, author or extra family claim')
    ci = q['github_ci']
    names = {'native', 'original (ubuntu-22.04, 3.7.17)', 'original (windows-2025, 3.7.9)',
             'portable (ubuntu-24.04, windows-2025)', 'portable (windows-2025, ubuntu-22.04)'}
    require(ci['run'] == 46633736121 and ci['conclusion'] == 'success' and len(ci['jobs']) == 5
        and {j['name'] for j in ci['jobs']} == names and all(j['conclusion'] == 'success' for j in ci['jobs']), 'All five declared jobs must pass')
    require(ci['linux_native_tests'] == dict(tests=17, failures=0, errors=0, skipped=0), 'Complete Linux native tests required')
    profiles = ci['original_profiles']
    require(len(profiles) == 2 and {p['complete_controls']['runtime']['system'] for p in profiles} == {'Windows', 'Linux'}, 'Both complete original-runtime platforms required')
    for p in profiles:
        s = p['complete_controls']; runtime = s['runtime']
        require(runtime['fork_commit'] == FORK and runtime['fork_version'] == '0.29.3' and not runtime['source_patched']
            and runtime['python_version'] == {'Windows': '3.7.9', 'Linux': '3.7.17'}[runtime['system']]
            and all(runtime['expected_distributions'][k] == v for k, v in {'tensorflow':'1.14.0','keras':'2.2.4','numpy':'1.16.6','deeplift':'0.6.13.0'}.items()), 'Original runtime identity changed')
        require(s['complete_original_values_compared'] == 578544 and s['complete_native_values_compared'] == 241872
            and s['tolerance'] == dict(relative=2e-11, absolute=2e-11), 'Whole original/native population and tolerance required')
        require(len(s['cases']) == 4 and {c['case']: tuple(c[k] for k in CASE_FIELDS) for c in s['cases']} == CASES, 'Every complete declared model/row/class/base population required')
        for c in s['cases']:
            require(c['reference_sequences_per_input'] == 100 and c['native_saved_replay'] == c['fresh_original_replay'] == 'PASS'
                and c['all_original_rows_models_classes_bases_retained'] and c['maximum_absolute_original_difference'] == 0.0
                and c['biological_dataset'] is False, 'No substituted references, incomplete result or missing replay')
        originals = p['original_executions_and_fresh_replays']
        require(len(originals) == 4 and {c['case'] for c in originals} == set(CASES), 'All four actual original execution records required')
        for c in originals:
            rows, length, models, outputs, _, _ = CASES[c['case']]; x = c['original_execution']; replay = c['fresh_original_replay']
            require(x['runtime'] == runtime and x['rows'] == rows and x['sequence_length'] == length
                and len(x['output_names']) == outputs and len(x['all_models']) == models and x['reference_count'] == 100
                and x['native_references_compared_to_original'] and all(x[k] is False for k in ['source_patched','model_trained','source_outputs_modified','author_recipe_reproduced']), 'Original source/model/reference census differs')
            require([m['index'] for m in x['all_models']] == list(range(models)), 'Repeated or missing model index')
            for m in x['all_models']:
                require(m['inference_phase'] and m['input_dtype'] == m['output_dtype'] == 'float32'
                    and m['session_devices'] and all(d['device_type'] in {'CPU','XLA_CPU'} for d in m['session_devices']), 'Actual original float32 CPU inference required')
                for kind, shape in [('hypothetical',[outputs,rows,length,4]),('predictions',[rows,outputs]),('background-mean',[rows,outputs])]:
                    f = m['files'][kind]
                    require(f['shape'] == shape and f['pin']['bytes'] == 8 * math.prod(shape) and re.fullmatch('[0-9a-f]{64}', f['pin']['sha256']), 'Every original output dimension and file identity required')
            expected = {f'source/model-{i}-{kind}.f64le' for i in range(models) for kind in ['hypothetical','predictions','background-mean']}
            expected |= {f'native/{kind}.f64le' for kind in ['hypothetical-mean','contributions-mean','predictions-mean','background-mean']}
            require(replay['status'] == 'PASS_FRESH_COMPLETE_ORIGINAL_GENOMIC_REPLAY' and replay['source_reexecuted']
                and len(replay['complete_numeric_files_compared']) == len(expected) and set(replay['complete_numeric_files_compared']) == expected, 'Every original fresh replay file required')
        n = p['negative_controls']
        require(len(n['cases']) == 14 and len({c['case'] for c in n['cases']}) == 14
            and n['actual_original_worker_timeout'] and n['all_observed_owned_processes_closed'] and not n['original_source_patched'], 'Complete actual refusal/timeout controls required')
        for c in n['cases']:
            require(c['expected_exit'] == c['actual_exit'] and c['actual_exit'] in [2,3] and not c['complete_result_admitted']
                and all(not z['same_identity_alive'] for z in c['observed_owned_processes']), 'No admitted failed prefix or observed live owned worker')
            if c['saved_verification_refusal']:
                require(c['historical_process_ledger_present'] and not c['original_worker_started'], 'Saved ledger cannot claim a fresh original worker')
    portable = ci['opposite_platform_saved_verification']
    require(len(portable) == 2 and {(p['result']['producer'],p['result']['consumer']) for p in portable}
        == {('windows-2025','ubuntu-24.04'),('ubuntu-22.04','windows-2025')}, 'Both opposite-platform verifications required')
    require(all(p['result']['exit_code'] == 0 and not p['result']['source_reexecuted']
        and not p['result']['original_producer_paths_available'] for p in portable), 'Portable native replay must work without original host paths or TensorFlow')


def qualified_sources(root, q):
    qualification(q)
    require(pin(root / Q) == Q_PIN, 'Published original qualification cannot be refreshed')
    require(all(pin(root / n) == wanted for n, wanted in q['source_files'].items()), 'Qualified original scientific source changed')
    local = q['local_windows_native_tests']; name = 'docs/literature/genomic-deepshap-validation/' + local['file']
    require(pin(root / name) == {k: local[k] for k in ['bytes','sha256']}
        and read(root / name)['tests'] == dict(tests=17, failures=0, errors=0, skipped=0), 'Bound Windows native qualification differs')


def predecessor(root):
    """Replay the frozen preceding transition; never store a duplicate metadata ZIP."""
    folder = root / prior.FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n: pin(root / n) for n in prior.CODE} == baseline['sources'], 'Previous qualified source identities changed')
    prior.qualified_sources(root, read(root / prior.Q))
    require(pin(folder / 'metadata-before.zip') == baseline['archive']
        and pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Required predecessor fixture changed')
    with zipfile.ZipFile(folder / 'metadata-before.zip') as z:
        require(len(z.namelist()) == len(META) and set(z.namelist()) == set(META), 'Whole predecessor metadata required')
        older = {n: z.read(n) for n in META}
    require({n: identity(v) for n,v in older.items()} == baseline['metadata'], 'Predecessor source bytes differ')
    registry = prior.archived_predecessor(root, older)
    before, registry, coverage = prior.transition(root, older, registry, read(root / prior.Q))
    require(read(folder / 'REGISTRY.json') == registry and read(root / prior.COVERAGE) == coverage
        and read(root / prior.PROOF) == prior.proof_record(), 'Previous whole catalog reconstruction differs')
    require(read(root / prior.REVIEWS_COMPAT) == prior.review_compatibility(older[META[7]], before[META[7]]), 'Earlier exact review addition differs')
    prior.metadata_tests(root)
    return before, registry


def role(old, pid):
    value = copy.deepcopy(old)
    value.update(original_genomic_upstream_component_available=True, selected_profile=PROFILE,
        selected_fork_commit=FORK, selected_profile_requires_explicit_user_choice=True, qualification=Q,
        references_per_sequence=100, complete_model_results=MEMBERS[pid], remaining_scope=REMAINING[pid])
    require(not value['native_component_available'] and not value['exact_author_recipe_qualified'] and not value['whole_paper_reproduced'], 'An original genomic operation does not qualify native tree attribution or author data')
    return value


def transition(root, before, registry, q):
    qualification(q)
    papers, inventory, summary, ledger = [json.loads(before[META[i]]) for i in [0,1,2,7]]
    prior.verify_fixed_cohort(root, root / DATA, papers)
    require(prior.validate(papers, inventory, summary, ledger, registry) == totals(), 'Exact preceding catalog arithmetic required')
    registry = copy.deepcopy(registry)
    for rows in [inventory, registry]:
        item = next(t for t in rows if t['id'] == 'shap')
        item.update(coverage_note=NOTE, qualified_operations={
            'native_tree_path': dict(kind='native', entry=prior.ENTRY, qualification=prior.Q),
            'original_genomic_dinuc100': dict(kind='upstream', entry=ENTRY, qualification=Q, profile=PROFILE, fork_commit=FORK)},
            additional_implementation_sources=[ENTRY], additional_native_helpers=[CORE], additional_workflow_qualifications=[Q])
    shap = next(t for t in inventory if t['id'] == 'shap')
    shap.update(implementation_scope=NOTE, validation_note=NOTE, paper_role_coverage=copy.deepcopy(REMAINING),
        source_review_status='complete-frozen-primary-source-census; native-tree-path-and-original-genomic-components-qualified; other-operations-and-author-recipes-open')
    for pid in MEMBERS:
        paper = next(p for p in papers if p['paper_id'] == pid)
        use = next(u for u in paper['tools'] if u['tool_id'] == 'shap')
        use['source_role_qualification'] = role(use['source_role_qualification'], pid)
        shap['paper_role_qualification'][pid] = copy.deepcopy(use['source_role_qualification'])
    summary.update(current_effective_registry=FOLDER + '/REGISTRY.json', shap_genomic_qualification=Q)
    require(prior.validate(papers, inventory, summary, ledger, registry) == totals(), 'Extending an existing family cannot increase any population or credit')
    after = dict(before)
    for i, value in [(0,papers),(1,inventory),(2,summary)]:
        after[META[i]] = encoded(value)
    require(after[META[7]] == before[META[7]], 'All2089 review bytes must remain exact')
    prefix = ('# Current original genomic and native tree SHAP operations\n\n' + NOTICE + '\n\n' + GENOMIC_NOTE
        + '\n\n**Warnings and required actions:** ' + ACTION
        + '\n\nSee [current SHAP catalog scope](../../genomic-shap-catalog.md). Earlier notices are retained history.\n\n---\n\n').encode()
    for name in META[3:7]:
        after[name] = prefix + before[name]
    aside = ('<aside id="genomic-shap-workflow-notice" class="genomic-current-notice"><h2>Genomic Deep SHAP workflow available</h2>'
        '<p>P067 and P138 have an explicit original genomic profile with 100 shuffled references per sequence and complete sets of ten or six model results. The existing native Tree SHAP operation remains available. Complete author analyses remain pending.</p>'
        '<p><a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/genomic-deep-shap.md">Setup and commands</a></p>'
        '<div data-current-actions class="genomic-current-actions"><strong>Warnings and required actions</strong><ul>'
        '<li>Missing, forbidden or unsupported prerequisites: <strong>SKIP3/exit3</strong>. Skip dependent assessment and supply the exact supported runtime and models.</li>'
        '<li>Data, integrity, capacity or execution failure: <strong>FAIL2/exit2</strong>. No completed prefix; read WARNINGS.md and FAILURE.json, diagnose and retry new paths.</li></ul></div>'
        '<details><summary>Scope, validation and remaining work</summary><p>' + html.escape(NOTICE) + '</p><p>' + html.escape(GENOMIC_NOTE)
        + '</p><p>' + html.escape(ACTION) + '</p></details></aside>')
    style = ('<style id="genomic-shap-current-style">.genomic-current-notice,#genomic-shap-history{box-sizing:border-box;max-width:1100px;width:calc(100% - 2rem);margin:1rem auto;padding:1rem;border:1px solid var(--border,#8798a0);border-radius:.6rem;overflow-wrap:anywhere}'
        '.genomic-current-notice h2{font-size:1.35rem;line-height:1.25;margin-top:0}.genomic-current-notice p{margin:.6rem 0}.genomic-current-actions{border-left:.25rem solid #b7791f;padding-left:.75rem;margin:1rem 0}.genomic-current-actions ul{padding-left:1.2rem;margin:.5rem 0}.genomic-current-actions li+li{margin-top:.5rem}</style>')
    for name in META[8:]:
        page = before[name].decode()
        require('<body>' in page and 'id="genomic-shap-workflow-notice"' not in page, 'Repeated or unknown report layout')
        if name == META[8]:
            match = re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
            require(match and json.loads(match[2]) == dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])), 'Embedded preceding metadata differs')
            payload = json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c')
            page = page[:match.start(2)] + payload + page[match.end(2):]
        head,body = page.split('<body>',1)
        marker = '<site-header root="./"></site-header>'
        require(body.count(marker) == 1 and '</head>' in head, 'Exact site chrome boundary required to preserve historical notices')
        history,content = body.split(marker,1)
        require(history.startswith('<aside') and '<main' not in history, 'Only preceding catalog notices may be collapsed')
        head = head.replace('</head>',style+'</head>',1)
        after[name] = (head + '<body>' + aside + '<details id="genomic-shap-history"><summary>Earlier catalog notices (history)</summary>'
            + history + '</details>' + marker + content).encode()
    coverage = dict(schema_version=1, tool_id='shap', qualification=Q, preceding_qualification=prior.Q,
        source_review=prior.SOURCE_REVIEW, scope=GENOMIC_NOTE, required_action=ACTION,
        per_paper_roles={pid: shap['paper_role_qualification'][pid] for pid in MEMBERS},
        every_existing_review_byte_unchanged=True, unrelated_providers_and_uses_unchanged=True,
        new_family_credit=0, new_native_family_credit=0, new_primary_review_credit=0,
        recovered_observations=0, whole_shap_package_admitted=False, author_recipe_reproduced=False, whole_goal_complete=False)
    return after, registry, coverage


def proof_record():
    return dict(schema_version=1,status='SCOPED_ORIGINAL_GENOMIC_SHAP_ADDED_TO_EXISTING_FAMILY', qualification=Q,
        guide=GUIDE, totals=totals(), new_family_credit=0,new_primary_review_credit=0,
        literature_pages_published=False,author_recipe_reproduced=False,whole_goal_complete=False)


def metadata_tests(root):
    r = read(root / TESTS)
    names = ['tools/literature/genomic_shap_workflow_catalog.py','tools/literature/test_genomic_shap_workflow_catalog.py']
    require(r['status'] == 'PASSED_GENOMIC_SHAP_METADATA_PRESERVATION_AND_ADMISSION_TESTS'
        and r['tests'] == 12 and r['failures'] == r['errors'] == r['skipped'] == 0
        and r['source_sha256'] == {n:pin(root/n)['sha256'] for n in names}
        and not r['qualifies_original_runtime'], 'Passing bound catalog preservation/mutation tests required')


def check(root):
    metadata_tests(root); qualified_sources(root, read(root / Q))
    before, registry = predecessor(root)
    folder = root / FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n:identity(v) for n,v in before.items()} == baseline['metadata']
        and {n:pin(root/n) for n in CODE} == baseline['sources'], 'Bound catalog reconstruction or scientific source differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums']
        and pin(root / prior.FOLDER / 'metadata-before.zip') == baseline['predecessor_archive'], 'Required exact checksum history/fixture differs')
    after, registry, coverage = transition(root,before,registry,read(root/Q))
    require(all((root/n).read_bytes() == raw for n,raw in after.items()), 'Catalog differs from exact scoped transition')
    require(read(folder/'REGISTRY.json') == registry and read(root/COVERAGE) == coverage and read(root/PROOF) == proof_record(), 'Registry, coverage or credit proof differs')
    previous = prior.checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes())
    current = prior.checksums((root/DATA/'SHA256SUMS').read_bytes())
    require(len(previous) == 998 and len(current) == 1000 and set(current) == set(previous) | {Path(n).name for n in NEW}, 'Complete checksum population differs')
    changed = {Path(n).name for n in META[:7]}
    for name, sha in previous.items():
        old = DATA + '/' + name
        require((identity(before[old])['sha256'] if old in before else pin(root/DATA/name)['sha256']) == sha, 'Previous checksum cannot reconstruct: '+name)
        require(name in changed or current[name] == sha, 'Unrelated checksum changed: '+name)
    prior.verify_sums(root,current)
    return totals()


def apply(root, private, out, cache):
    require(out.is_relative_to(private) and not out.exists()
        and {p.name for p in (root/FOLDER).iterdir()} == {'.gitattributes'}, 'New scoped admission and private output paths required')
    metadata_tests(root)
    require(prior.source.collect(root,cache) == read(root/prior.SOURCE_REVIEW), 'Complete frozen primary source census differs')
    require(prior.check(root) == totals(), 'Whole current predecessor must verify before mutation')
    q = read(root/Q); qualified_sources(root,q)
    before, registry = predecessor(root)
    require(all((root/n).read_bytes() == v for n,v in before.items()), 'Preceding whole metadata differs')
    after, registry, coverage = transition(root,before,registry,q)
    previous = (root/DATA/'SHA256SUMS').read_bytes(); sums = prior.checksums(previous); prior.verify_sums(root,sums)
    out.mkdir(); folder = root/FOLDER
    (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous)
    (folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1, metadata={n:identity(v) for n,v in before.items()},
        predecessor_archive=pin(root/prior.FOLDER/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),
        sources={n:pin(root/n) for n in CODE}, duplicate_metadata_archive_created=False)))
    (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v) for n,v in before.items()},after={n:identity(v) for n,v in after.items()},totals=totals())))
    for i,(name,raw) in enumerate(after.items()):
        require((root/name).read_bytes() == before[name], 'Concurrent metadata change')
        stage=out/('stage-'+str(i));stage.write_bytes(raw);os.replace(stage,root/name)
    for name,value in [(FOLDER+'/REGISTRY.json',registry),(COVERAGE,coverage),(PROOF,proof_record())]:
        (root/name).write_bytes(encoded(value))
    for name in [n for n in META[:7] if n.startswith(DATA+'/')] + NEW:
        sums[Path(name).name]=pin(root/name)['sha256']
    newline='\r\n' if previous.count(b'\n') == previous.count(b'\r\n') else '\n'
    stage=out/'SHA256SUMS';stage.write_bytes(''.join(sha+'  '+name+newline for name,sha in sorted(sums.items())).encode())
    os.replace(stage,root/DATA/'SHA256SUMS')
    value=check(root)
    (out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ORIGINAL_GENOMIC_SHAP_CATALOG_EXTENSION',totals=value,checksums=len(sums),whole_goal_complete=False)))
    return value


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--apply',action='store_true')
    parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--xml-cache',type=Path)
    args=parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache,'Apply requires private receipts and complete frozen XML cache')
        value=apply(args.root.resolve(),args.private.resolve(),args.out.resolve(),args.xml_cache.resolve())
    else:
        value=check(args.root.resolve())
    print(json.dumps(value,indent=2))
