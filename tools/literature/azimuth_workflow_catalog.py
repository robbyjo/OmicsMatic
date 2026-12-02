# SPDX-License-Identifier: GPL-3.0-or-later
"""Admit one complete Azimuth family; preserve all2100 existing reviews as exact bytes."""
import argparse
import copy
from collections import Counter
import html
import json
import os
from pathlib import Path
import re
import minfi_workflow_catalog as prior
from azimuth051 import source_audit as source
from azimuth051.qualification import qualification as original_qualification,PRODUCER,PROFILES,RUNTIME_PROFILE
from azimuth051.collect_qualification import CODE as ORIGINAL_CODE,REVIEWERS as ORIGINAL_REVIEWERS
from ascat_catalog import checksums,verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
ROOT,DATA,META=prior.ROOT,prior.DATA,prior.META
read,pin,identity,encoded,require=prior.read,prior.pin,prior.identity,prior.encoded,prior.require
FOLDER='docs/literature/azimuth-catalog-admission'
VALIDATION='docs/literature/azimuth-catalog-validation'
Q='docs/literature/azimuth051-runtime-validation/QUALIFICATION.json'
Q_PIN={'bytes': 387202, 'sha256': '8657e22dd04923861d91ccd70a07a656b637c140d8b1d117dd0647c5f9ee2098'} # Complete observed controls; no prefix admission.
SOURCE_REVIEW='docs/literature/azimuth051-source-audit/SOURCE-REVIEW.json'
SOURCE_REPLAY,TESTS=VALIDATION+'/SOURCE-REPLAY.json',VALIDATION+'/CATALOG-TESTS.json'
GUIDE='docs/azimuth-catalog.md'
ENTRY='src/main/java/org/jlinalg/cli/AzimuthToolsCli.java'
MARKER_ENTRY='src/main/java/org/jlinalg/cli/AzimuthMarkersCli.java'
OLD_ENTRY=None
COVERAGE,PROOF,REVIEWS_COMPAT=[DATA+'/azimuth-workflow-'+name+'.json'for name in ['coverage','validation','reviews-shared-source-compatibility']]
NEW=[COVERAGE,PROOF,REVIEWS_COMPAT]
MEMBERS=['P123','P187','P213']
ROLE_ROWS={row['paper_id']:row for row in read(ROOT/SOURCE_REVIEW)['already_reviewed_paper_roles']}
NOTE=('Original Azimuth0.5.1 RNA reference mapping and complete current portal marker-panel membership are available through standalone Java workflows. '
    'Six original whole-query jobs and three fresh replay pairs qualify full31021-cell PBMC counts,272867-cell liver counts and31021-cell trusted Seurat-object controls; all669818 query-cell instances remain. '
    'Complete native audits check29251468 score entries,1463720 label/maxima and1696295886 other numeric entries; they do not independently fit anchors, SCT, homology or UMAP or invent the missing anchor-to-reference binding. '
    'The explicit original Seurat constructor records21 liver feature-name changes per run while every numeric slot and cell remains unchanged. Original namespaces remain unmodified. '
    'The native marker workflow preserves all1246 ranked rows/125 classes across five portal levels, including9/9/8-marker source lists and literal spellings. '
    'No paper establishes an Azimuth edition or exact reference/panel release. One upstream family adds no native/helper or primary-review credit. Author QC, manual review, label merging, downstream tests and biological reproduction remain open.')
REMAINING={
 'P123':'Use qualified PBMC1.0.0 reference mapping and current locked marker panels to support reference-informed review. Azimuth edition, reference release and exact author command are unreported;0.5.1 is an explicit new-analysis choice. Manual major/fine annotation using marker genes and earlier studies remains a human/source-specific operation. Scanpy1.9.8 and Harmony preprocessing remain separate.',
 'P187':'Use qualified liver1.0.0 reference RNA annotation transfer on explicitly supplied supported counts/Seurat inputs. Azimuth edition, liver release and exact command are unreported. The complete272867-cell pre-QC software control is not the author cohort. Actual decontamination, Harmony/IntegrateLayers processing, count suitability and the author recipe remain separate; no custom correction or filtering occurs.',
 'P213':'Use qualified PBMC L1/L2 mapping and the complete locked L2 marker panel:300 ranked rows/215 unique genes, with exact case-sensitive gene membership. The original edition/release/panel identity is unreported; equal gene counts do not establish historical list identity. Seurat4.4.0 is adjacent preprocessing, not an Azimuth version. Dendritic-label merging, rare-cell exclusions, proportions, unique-gene overlap and enrichment tests remain separate.'}
ACTION=('Use org.jlinalg.cli.AzimuthToolsCli and org.jlinalg.cli.AzimuthMarkersCli; read docs/azimuth-tools.md. Original RNA execution needs the separately prepared exact permitted native Linux R4.6.2/Azimuth0.5.1/Seurat6.0.1/SeuratObject5.4.0 provider. '
    'Missing/forbidden or unsupported provider/profile/network capability: SKIP3/exit3; skip dependent analysis and finish separate allowed preparation. Windows supports complete saved native verification and native marker membership. '
    'Original RunAzimuth reads its fixed public homologs.rds URL: require explicit allow_reference_network:true and matching locked pre/post reads; these do not authenticate intervening wire bytes. Analysis never installs software. '
    'Invalid data, source/integrity, whole-cohort capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Read outer WARNINGS.md/FAILURE.json, worker.stderr, session/original.stderr and all original warnings. Resolve the cause using NEW paths and complete populations. '
    'The explicit counts-dgC-original-constructor profile retains original underscore/pipe-to-dash behavior with all supplied/constructed IDs and unchanged count slots recorded. Trusted Seurat RDS bypasses construction. No custom gene repair, rounding, cell/feature/dimension reduction or silent provider fallback. '
    'Keep mapping-model classes distinct from portal marker classes, preserve original score-feature-name and model/neighbour warnings, and count unique genes explicitly for panel-wide overlap. No enrichment/background choice is supplied. '
    'Require outer COMPLETED.json and identical-producing-JAR --verify. Fresh --replay-original compares all exported numeric values/axes/labels; opaque RDS timestamps/pointers are retained separately. Saved hashes are integrity checks, not execution authentication. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.')
NOTICE=('250 frozen papers;456 labels;495 providers;2751 observations;2100 reviewed uses and651 pending. '
    'There are209 scoped families (38 native,171 upstream) and228 missing labels. One Azimuth upstream family is added; all2100 existing reviews remain byte-identical, including its three previously reviewed roles. '
    'No new native/helper, primary-review, label or observation credit. Whole-goal completion remains open.')
CODE=sorted(set(['tools/literature/azimuth_workflow_catalog.py','tools/literature/test_azimuth_workflow_catalog.py',
    'tools/literature/azimuth051/check_catalog_ui.cjs',GUIDE,TESTS,Q,SOURCE_REVIEW,SOURCE_REPLAY,
    FOLDER+'/.gitattributes',VALIDATION+'/.gitattributes']+ORIGINAL_CODE+ORIGINAL_REVIEWERS))


def totals():
    value=prior.totals();value.update(scoped_families=209,upstream=171,missing_labels=228);return value


def qualification(q):
    original_qualification(q)
    require(q['totals']['original_jobs']==6 and q['totals']['fresh_replay_pairs']==3,'Every complete original input branch required')


def qualified_sources(root,q):
    qualification(q)
    require(Q_PIN is not None and pin(root/Q)==Q_PIN,'Complete frozen observed qualification required; no prefix admission')
    require(all(pin(root/name)==expected for name,expected in (q['source_files']|q['qualification_reviewers']).items()),'Original producing/reviewer source changed')
    audit=read(root/SOURCE_REVIEW)
    require(q['source_review']==audit and list(ROLE_ROWS)==MEMBERS and all(row['original_reported_version'] is None for row in ROLE_ROWS.values()),'Complete frozen source roles and unreported editions required')


def predecessor(root):
    before, registry = prior.predecessor(root)
    prior.qualified_sources(root, read(root / prior.Q)); prior.metadata_tests(root)
    folder = root / prior.FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n: identity(v) for n, v in before.items()} == baseline['metadata'] and {n: pin(root / n) for n in prior.CODE} == baseline['sources'], 'Exact preceding catalog reconstruction/source differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Exact preceding checksum fixture differs')
    before, registry, coverage = prior.transition(root, before, registry, read(root / prior.Q))
    require(read(folder / 'REGISTRY.json') == registry and read(root / prior.COVERAGE) == coverage and read(root / prior.PROOF) == prior.proof_record(), 'Preceding registry/coverage/proof differs')
    return before, registry


def source_replay(root,before,cache,out):
    require(not out.exists(),'Fresh labelled full-source replay required')
    replay=source.collect(root,cache);require(replay==read(root/SOURCE_REVIEW),'All250 XMLs and every case-insensitive context must replay exactly')
    result=dict(status='PASS_COMPLETE_250_XML_AZIMUTH_SOURCE_REPLAY',counts=replay['counts'],source_census=pin(root/SOURCE_REVIEW),qualification=Q_PIN,
        preceding_metadata={name:identity(before[name])for name in [META[0],META[7]]},review_ledger_read_by_census=False,raw_primary_text_published=False,whole_goal_complete=False)
    out.write_bytes(encoded(result));return result


def role(pid):
    row=ROLE_ROWS[pid]
    return dict(paper_id=pid,primary_anchors=copy.deepcopy(row['primary_anchors']),reported_operations=copy.deepcopy(row['reported_operations']),
        reported_version=None,raw_version_reported_near_name=None,available_runtime_profiles={'0.5.1':RUNTIME_PROFILE},selected_runtime_edition=None,
        reported_edition_available_in_qualified_workflow=False,new_analysis_profile_requires_explicit_choice=True,
        historical_author_runtime_authenticated=False,historical_reference_or_panel_release_inferred=False,
        qualification=Q,source_review=SOURCE_REVIEW,exact_author_recipe_qualified=False,whole_paper_reproduced=False,remaining_scope=REMAINING[pid])


def transition(root,before,registry,q):
    qualification(q);audit=read(root/SOURCE_REVIEW)
    papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]]
    verify_fixed_cohort(root,root/DATA,papers)
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Exact208-family predecessor required')
    require(len(ledger['reviews'])==2100 and sum(r['tool_id']=='azimuth'for r in ledger['reviews'])==3,'All2100 existing reviews, including three Azimuth roles, required')
    registry=copy.deepcopy(registry)
    for pid in MEMBERS:
        paper=next(p for p in papers if p['paper_id']==pid);use=next(u for u in paper['tools']if u['tool_id']=='azimuth');row=ROLE_ROWS[pid]
        require(use['version_reported_near_name'] is None and use['use_summary']==row['use_summary']
            and use['implementation_scope_note']==row['implementation_scope_note'] and 'source_role_qualification'not in use,
            'Existing raw edition/review changed or admission repeated')
        require(any(use['evidence_paragraph_index']==a['paragraph_index'] and use['evidence_paragraph_sha256']==a['paragraph_sha256']for a in row['primary_anchors']), 'Original primary anchor differs')
        use['source_role_qualification']=role(pid)
    definition=next(t for t in registry if t['id']=='azimuth')
    require(definition['current_coverage']=='missing' and definition['existing_source'] is None,'Preceding missing workflow required')
    definition.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE)
    tool=next(t for t in inventory if t['id']=='azimuth')
    require(tool['implementation_status']=='missing' and tool['papers']==MEMBERS,'Original three-paper Azimuth membership required')
    retained=tool['source_review_qualification']
    tool.update(copy.deepcopy(definition),implementation_status='upstream-adapter-validated',implementation_source=ENTRY,implementation_scope=NOTE,
        validation_note=NOTE,native_component_family_credit=0,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,
        historical_source_review_qualification=retained,marker_workflow_source=MARKER_ENTRY,paper_role_coverage=copy.deepcopy(REMAINING),
        paper_role_qualification={pid:role(pid)for pid in MEMBERS},source_review_status='complete-frozen-primary-source-census; original051-RNA-and-locked-marker-roles-qualified; historical-author-recipes-open')
    summary.update(current_effective_registry=FOLDER+'/REGISTRY.json',azimuth_workflow_qualification=Q,
        implementation_status_counts=dict(Counter(t['implementation_status']for t in inventory)))
    for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
    require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole resulting catalog arithmetic differs')
    after=dict(before)
    for index,value in [(0,papers),(1,inventory),(2,summary)]:after[META[index]]=encoded(value)
    require(after[META[7]]==before[META[7]],'Every existing review byte must remain untouched')
    prefix=('# Current original Azimuth RNA mapping and marker panels\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION
        +'\n\nSee [current Azimuth catalog scope](../../azimuth-catalog.md). Earlier notices are retained history.\n\n---\n\n').encode()
    for name in META[3:7]:after[name]=prefix+before[name]
    aside=('<aside id="azimuth-workflow-notice" class="azimuth-current-notice"><h2>Azimuth RNA mapping and marker panels available</h2>'
        '<p>All three paper editions/reference releases remain unreported. Original source normalization and complete populations are explicit; no author recipe is inferred.</p>'
        '<p><a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/azimuth-tools.md">Setup and commands</a></p>'
        '<div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><ul>'
        '<li>Missing/forbidden or unsupported exact provider/profile/network capability: <strong>SKIP3/exit3</strong>. Skip dependent analysis and separately supply permitted prerequisites. Keep WSL disabled.</li>'
        '<li>Original RNA execution needs explicit <code>allow_reference_network:true</code> for its locked homology URL. No software install or namespace patch occurs during analysis.</li>'
        '<li>Data, capacity, integrity or numerical failure: <strong>FAIL2/exit2</strong>. No completed prefix. Read WARNINGS.md/FAILURE.json and original stderr; diagnose and retry NEW paths.</li></ul></div>'
        '<details><summary>Scope, validation and remaining work</summary><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p>'+html.escape(ACTION)+'</p></details></aside>')
    style=('<style id="azimuth-current-style">.azimuth-current-notice,#azimuth-history{box-sizing:border-box;max-width:1100px;width:calc(100% - 2rem);margin:1rem auto;padding:1rem;border:1px solid var(--border,#8798a0);border-radius:.6rem;overflow-wrap:anywhere}.azimuth-current-notice h2{font-size:1.35rem;line-height:1.25;margin-top:0}.azimuth-current-actions{border-left:.25rem solid #b7791f;padding-left:.75rem;margin:1rem 0}.azimuth-current-actions ul{padding-left:1.2rem}.azimuth-current-actions li+li{margin-top:.5rem}site-header label>span.skip-link{position:absolute;inset:auto;width:1px;height:1px;padding:0;margin:-1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap;border:0}</style>')
    for name in META[8:]:
        page=before[name].decode();require('<body>'in page and 'id="azimuth-workflow-notice"'not in page,'Repeated or unknown report layout')
        if name==META[8]:
            match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
            require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Preceding embedded metadata differs')
            payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c')
            page=page[:match.start(2)]+payload+page[match.end(2):]
        head,body=page.split('<body>',1);marker='<site-header root="./"></site-header>'
        require(body.count(marker)==1 and '</head>'in head,'Exact site chrome boundary required')
        history,content=body.split(marker,1);require(history.startswith('<aside') and '<main'not in history,'Only preceding notices may be collapsed')
        after[name]=(head.replace('</head>',style+'</head>',1)+'<body>'+aside+'<details id="azimuth-history"><summary>Earlier catalog notices (history)</summary>'+history+'</details>'+marker+content).encode()
    coverage=dict(schema_version=1,tool_id='azimuth',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,
        per_paper_roles={pid:role(pid)for pid in MEMBERS},every_preceding_review_unchanged=True,complete_review_ledger_byte_identical=True,
        raw_existing_extraction_fields_unchanged=True,unrelated_providers_and_uses_unchanged=True,new_family_credit=1,new_native_family_credit=0,
        new_primary_review_credit=0,recovered_observations=0,whole_azimuth_package_admitted=False,author_recipe_reproduced=False,whole_goal_complete=False)
    return after,registry,coverage


def review_compatibility(before,after):
    require(before==after and len(json.loads(before)['reviews'])==2100,'Entire existing review ledger must remain byte-identical')
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['azimuth'],
        scope='No primary reviews appended or edited; every2100 existing review byte remains unchanged.',
        before_bytes=len(before),before_sha256=identity(before)['sha256'],after_sha256=identity(after)['sha256'],paths=[])


def proof_record():
    return dict(schema_version=1,status='SCOPED_ORIGINAL_AZIMUTH051_RNA_AND_COMPLETE_LOCKED_MARKER_ROLES',qualification=Q,
        source_review=SOURCE_REVIEW,source_replay=SOURCE_REPLAY,guide=GUIDE,totals=totals(),new_family_credit=1,new_native_family_credit=0,
        new_primary_review_credit=0,complete_review_ledger_byte_identical=True,literature_pages_published=False,author_recipe_reproduced=False,whole_goal_complete=False)


def metadata_tests(root):
    value=read(root/TESTS);names=['tools/literature/azimuth_workflow_catalog.py','tools/literature/test_azimuth_workflow_catalog.py']
    require(value['status']=='PASSED_AZIMUTH_METADATA_PRESERVATION_AND_ADMISSION_TESTS' and value['tests']==14
        and value['failures']==value['errors']==value['skipped']==0 and value['source_sha256']=={name:pin(root/name)['sha256']for name in names}
        and value['qualifies_original_runtime'] is False,'Passing source-bound preservation/admission controls required')


def check(root):
    metadata_tests(root); qualified_sources(root, read(root / Q)); before, registry = predecessor(root)
    folder = root / FOLDER; baseline = read(folder / 'BASELINE.json')
    require({n: identity(v) for n, v in before.items()} == baseline['metadata'] and {n: pin(root / n) for n in CODE} == baseline['sources'], 'Bound complete reconstruction/source differs')
    require(pin(folder / 'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'], 'Preceding exact checksums differ')
    after, registry, coverage = transition(root, before, registry, read(root / Q))
    require(all((root / n).read_bytes() == raw for n, raw in after.items()), 'Current catalog differs from exact scoped transition')
    require(read(folder / 'REGISTRY.json') == registry and read(root / COVERAGE) == coverage and read(root / PROOF) == proof_record()
        and read(root / REVIEWS_COMPAT) == review_compatibility(before[META[7]], after[META[7]]), 'Registry/coverage/proof/inverse differs')
    require(read(root / SOURCE_REPLAY)['status'] == 'PASS_COMPLETE_250_XML_AZIMUTH_SOURCE_REPLAY'
        and read(root / SOURCE_REPLAY)['counts'] == read(root / SOURCE_REVIEW)['counts'], 'Complete primary-source replay proof missing')
    previous = checksums((folder / 'PREVIOUS-SHA256SUMS').read_bytes()); current = checksums((root / DATA / 'SHA256SUMS').read_bytes())
    require(len(previous) == 1012 and len(current) == 1015 and set(current) == set(previous) | {Path(n).name for n in NEW}, 'Complete checksum population differs')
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
        if raw == before[name]: continue
        stage = out / ('stage-' + str(i)); stage.write_bytes(raw); os.replace(stage, root / name)
    for name, value in [(FOLDER + '/REGISTRY.json', registry), (COVERAGE, coverage), (PROOF, proof_record()), (REVIEWS_COMPAT, review_compatibility(before[META[7]], after[META[7]]))]:
        (root / name).write_bytes(encoded(value))
    for name in [n for n in META[:7] if n.startswith(DATA + '/')]+NEW: sums[Path(name).name] = pin(root / name)['sha256']
    newline = '\r\n' if previous.count(b'\n') == previous.count(b'\r\n') else '\n'
    stage = out / 'SHA256SUMS'; stage.write_bytes(''.join(sha + '  ' + name + newline for name, sha in sorted(sums.items())).encode())
    os.replace(stage, root / DATA / 'SHA256SUMS')
    result = check(root)
    (out / 'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ORIGINAL_AZIMUTH_CATALOG_ADMISSION', totals=result, checksums=len(sums), whole_goal_complete=False)))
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
