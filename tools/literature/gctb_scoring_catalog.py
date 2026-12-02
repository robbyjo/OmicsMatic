"""Reconstruct the preceding catalog and admit the three source-reviewed GCTB scoring roles."""
import argparse
from collections import Counter
import copy
import html
import json
import os
from pathlib import Path
import re
import tempfile

import azimuth_workflow_catalog as prior
from gctb205 import source_audit
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums, verify_sums

ROOT, DATA, META = prior.ROOT, prior.DATA, prior.META
encoded, read, identity, pin, require = prior.encoded, prior.read, prior.identity, prior.pin, prior.require
REGISTRY = 'docs/literature/gctb-scoring-catalog/REGISTRY.json'
COVERAGE = DATA+'/gctb-scoring-coverage.json'
PROOF = DATA+'/gctb-scoring-validation.json'
SUMS = DATA+'/SHA256SUMS'
PREVIOUS_SUM = '377a7b49de5e6b74d5821347c3774fe3bd89ed88cae74afce42be6903375d63a'
BASE = 'docs/literature/'
CENSUS = BASE+'gctb205-source-audit/SOURCE-REVIEW.json'
EIGEN = BASE+'gctb205-source-audit/R-EIGEN-WORKFLOW-QUALIFICATION.json'
AUTHORS = BASE+'gctb205-sparse-validation/P140-SOURCES.json'
SPARSE = BASE+'gctb205-sparse-validation/QUALIFICATION.json'
RC = BASE+'gctb255-validation/QUALIFICATION.json'
PINS = {
    CENSUS:'57e75973d51eacb86ed178c80f2555141ffdb322f8bc359e5fd4ca61d8da70d3',
    EIGEN:'d8bcaa4ad7d9378f7b9ff3c21abfaa541520d0bd2127938f56f906a0047e1c08',
    AUTHORS:'7659e4326660c9f82e3925018e0433fb48b2255f5d30f9e6489402b271602d28',
    SPARSE:'e6aacd547003c2b485875a6fa5c36497a6f980452420bac8c60795abec05ad17',
    RC:'05a15b3656502e601de751455f40f22e2de50c22d5741bcdb5a77cf43e0b8db0',
    BASE+'gctb205-sparse-validation/WINDOWS-CHECKS.json':'f00caea58e82723fc10fa1ef3e4d7412cb8222bb1b987b90ebabaa862ac6bd3e',
    BASE+'gctb255-validation/WINDOWS-CHECKS.json':'7e0a79c00afc788c0a67ed536a55122b5c7579c8e8c986509a50df92101f3c56',
}
ENTRY = 'src/main/java/org/jlinalg/cli/'
JAVA_SOURCES = {
    ENTRY+'GctbSparseAudit.java': 'd7e01788bd78946dce78a19fd31707324bfeeb72223febc65dc9b233e2f289fd',
    ENTRY+'GctbSparseToolsCli.java': 'cc32484ddb9af178e2f5efd582c6f72b2201bde668a3435c796f26c3d9f99702',
    'src/main/java/org/jlinalg/gwas/GctbSparseLd.java': '35f94389009dc56e37349171dc677ce9668a7b4a55175f34593eb208c6b3208a',
    ENTRY+'GctbRcAudit.java': '7d80a6b1dd280af1a72b5bc21b13f3acf48c47044dc4d283743d4fb227416d49',
    ENTRY+'GctbRcToolsCli.java': 'f6b5577fff102eeb7c645dc4cecec5a6f93d6b3cbce06af747c9834b75304554',
}
MODELS = {
    'P140':('SBayesR','2.05beta_Linux','2.05beta',ENTRY+'GctbSparseToolsCli.java',SPARSE),
    'P141':('SBayesRC',None,'2.5.5',ENTRY+'GctbRcToolsCli.java',RC),
    'P240':('SBayesR',None,'2.05beta',ENTRY+'GctbToolsCli.java',EIGEN),
}
P140_SCOPE = ('Archived Lifelines code names GCTB 2.05beta, the band_ukb_10k_hm3 sparse LD reference, 22 chromosome-specific fits per field, '
    'four mixture components, 10000 iterations and 2000 burn-in. The archived workflow lacks the cleaned-summary conversion and weight-concatenation helpers. '
    'PLINK scoring, parental PGIs and the analysis in authorized Lifelines genotypes remain separate.')
NOTE = ('GCTB 2.05beta sparse and eigen SBayesR estimate SNP weights. GCTB 2.5.5 performs annotated SBayesRC. '
        'P140 supplies its sparse model settings in archived code. P141 and P240 leave the author edition unspecified. '
        'One original-tool family covers three reviewed uses. The native LD reader and posterior checks are components of these workflows.')
ACTION = ('Exit 3: skip the dependent fit until the permitted Linux runtime and matched inputs are available. '
          'Exit 2: inspect FAILURE.json and original worker logs, correct the failure and retry in a new directory. '
          'Require successful saved verification. For P140 the public chromosome 22 control has five deficient mixture-count iterations. '
          'For P141 the tutorial has an undefined annotation SD. Use the explicit weights-only mode for scoring and exclude the affected parameter estimates from inference.')


def totals():
    return dict(prior.totals(),reviewed_uses=2103,pending_uses=648,scoped_families=210,upstream=172,missing_labels=227)


def predecessor(root):
    before, registry = prior.predecessor(root)
    prior.qualified_sources(root,read(root/prior.Q))
    prior.metadata_tests(root)
    folder = root/prior.FOLDER
    baseline = read(folder/'BASELINE.json')
    require({n:identity(v) for n,v in before.items()} == baseline['metadata'] and
            {n:pin(root/n) for n in prior.CODE} == baseline['sources'],'Previous catalog sources or baseline changed')
    require(pin(folder/'PREVIOUS-SHA256SUMS') == baseline['previous_checksums'],'Previous checksum evidence changed')
    after, registry, cover = prior.transition(root,before,registry,read(root/prior.Q))
    require(read(folder/'REGISTRY.json') == registry and read(root/prior.COVERAGE) == cover and
            read(root/prior.PROOF) == prior.proof_record() and
            read(root/prior.REVIEWS_COMPAT) == prior.review_compatibility(before[META[7]],after[META[7]]),
            'Preceding registry or review proof changed')
    previous = (folder/'PREVIOUS-SHA256SUMS').read_bytes()
    sums = checksums(previous)
    for name in META[:7]+prior.NEW:
        sums[Path(name).name] = identity(after[name])['sha256'] if name in after else pin(root/name)['sha256']
    newline = '\r\n' if previous.count(b'\r\n') == previous.count(b'\n') else '\n'
    after[SUMS] = ''.join(d+'  '+n+newline for n,d in sorted(sums.items())).encode()
    require(identity(after[SUMS])['sha256'] == PREVIOUS_SUM and len(sums)==1015,'Could not reconstruct the published predecessor checksum manifest')
    return after, registry


def paper_roles(root, cache):
    require(all(identity(encoded(read(root/n)))['sha256']==sha for n,sha in PINS.items()),'Changed source or qualification record')
    require(all(pin(root/n)==expected for n,expected in read(root/EIGEN)['source_files'].items()),'R-eigen workflow source changed')
    require(all(identity((root/n).read_bytes().replace(b'\r\n',b'\n'))['sha256']==sha for n,sha in JAVA_SOURCES.items()),
            'Sparse or annotated workflow source changed')
    census = read(root/CENSUS)
    if cache is not None:
        require(source_audit.collect(root,cache) == census,'Frozen primary-text census differs')
    r = read(root/SPARSE)
    require(r['all_scientific_files_equal_across_independent_original_production_and_replay'] and
            len(r['complete_synthetic_autosomes']['audit'])==22 and r['complete_chr22']['audit']['22']['retained_snps']==16734,
            'Incomplete sparse chromosome qualification')
    roles = {}
    reviews = []
    for candidate in census['primary_review_candidates']:
        review = copy.deepcopy(candidate)
        pid = next(pid for pid,a in census['anchors'].items() if a['pmcid']==review['pmcid'])
        model, reported, edition, entry, q = MODELS[pid]
        require(pid not in roles and census['anchors'][pid]['reported_provider_version']==reported,'Duplicate or misattributed review')
        if pid=='P140':
            review['implementation_scope_note'] = P140_SCOPE
        role = dict(model=model,reported_provider_edition=reported,available_runtime_edition=edition,
                    source=entry,qualification=q,primary_census=CENSUS,
                    remaining_scope=review['implementation_scope_note'],author_cohort_reproduced=False)
        if pid=='P140':
            role.update(author_code_manifest=AUTHORS,source_command_anchored=True)
        roles[pid] = role
        reviews.append(review)
    require(set(roles)==set(MODELS) and census['separate_unadmitted_recovery_candidate']['model']=='SBayesS','Incorrect paper membership')
    return roles,reviews


def render_paper_editions(page):
    label = '${esc(t.tool)}${ascatVersion(t)}'
    scope = '${t.implementation_scope_note?'
    require(page.count(label)==page.count(scope)==1,'Unexpected paper table renderer')
    return page.replace(label, "${t.tool_id==='sbayesr'?esc(t.source_role_qualification.model)"
        "+'<br>Reported GCTB edition: '+esc(t.source_role_qualification.reported_provider_edition??'unreported')"
        "+'<br>Available runtime: '+esc(t.source_role_qualification.available_runtime_edition):esc(t.tool)+ascatVersion(t)}").replace(
        scope, "${t.tool_id==='sbayesr'?'<p>'+esc(t.implementation_scope_note)+'</p>':t.implementation_scope_note?")


def reports(before,after,papers,tools,summary):
    counts = '250 papers · 210 scoped tool families (38 native, 172 upstream) · 2,103 reviewed uses · 648 pending uses · 227 missing labels'
    link = 'https://github.com/robbyjo/OmicsMatic/blob/main/docs/'
    markdown = (f'# GCTB polygenic scoring\n\n{counts}.\n\n{NOTE}\n\n**Warnings and required actions**\n\n{ACTION}\n\n'
                '[Sparse SBayesR](../../gctb-sparse-tools.md) · [R-eigen](../../gctb-tools.md) · [Annotated SBayesRC](../../gctb-rc-tools.md)\n\n---\n\n').encode()
    for n in META[3:7]:
        after[n] = markdown+before[n]
    aside = ('<aside id="gctb-scoring-notice" class="azimuth-current-notice"><h2>GCTB polygenic scoring</h2><p>'+counts+'</p><p>'
             +html.escape(NOTE)+'</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>'
             +html.escape(ACTION)+'</p></div><p><a href="'+link+'gctb-sparse-tools.md">Sparse SBayesR</a> · <a href="'+link+
             'gctb-tools.md">R-eigen</a> · <a href="'+link+'gctb-rc-tools.md">Annotated SBayesRC</a></p></aside>')
    for n in META[8:]:
        page = before[n].decode()
        if n==META[8]:
            match = re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
            require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),
                        summary=json.loads(before[META[2]])),'Inconsistent embedded predecessor catalog')
            payload = json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace('<','\\u003c')
            page = render_paper_editions(page[:match.start(2)] + payload + page[match.end(2):])
        head,body = page.split('<body>',1)
        marker = '<site-header root="./"></site-header>'
        require(body.count(marker)==1 and body.startswith('<aside id="azimuth-workflow-notice"'),'Changed report structure')
        history, content = body.split(marker,1)
        after[n] = (head+'<body>'+aside+'<details id="gctb-history"><summary>Earlier catalog notices</summary>'+history+'</details>'+marker+content).encode()


def transition(root,before,registry,roles,reviews):
    papers,tools,summary,ledger = [json.loads(before[META[i]]) for i in (0,1,2,7)]
    verify_fixed_cohort(root,root/DATA,papers)
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),'Expected intact 209-family catalog')
    registry = copy.deepcopy(registry)
    original_reviews = ledger['reviews'][:]
    require(not any(r['tool_id']=='sbayesr' for r in original_reviews),'Pre-existing review for this family')
    for review in reviews:
        paper = next(p for p in papers if p['pmcid']==review['pmcid'])
        use = next(u for u in paper['tools'] if u['tool_id']=='sbayesr')
        pid = paper['paper_id']
        require(paper['doi']==review['doi'] and use['evidence_paragraph_sha256']==review['evidence_paragraph_sha256'] and
                use['version_reported_near_name'] is None,'Raw source anchor changed for '+pid)
        use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],
                   supporting_evidence=copy.deepcopy(review['supporting_evidence']),
                   review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',
                   evidence_selection='individually-reviewed-complete-named-context-census',source_role_qualification=roles[pid])
        ledger['reviews'].append(review)
    definition=next(t for t in registry if t['id']=='sbayesr')
    tool=next(t for t in tools if t['id']=='sbayesr')
    require(definition['current_coverage']==tool['implementation_status']=='missing' and tool['papers']==list(MODELS),'Previous family state differs')
    definition.update(current_coverage='upstream-adapter-validated',existing_source=MODELS['P140'][3],coverage_note=NOTE)
    tool.update(definition,implementation_status=definition['current_coverage'],implementation_source=definition['existing_source'],
                implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=COVERAGE,source_review_qualification=CENSUS,
                paper_role_qualification=roles,paper_role_coverage={p:r['remaining_scope'] for p,r in roles.items()})
    summary.update(current_effective_registry=REGISTRY,gctb_scoring_qualification=PROOF,reviewed_tool_uses=len(ledger['reviews']),
                   pending_tool_use_reviews=summary['paper_tool_observations']-len(ledger['reviews']),
                   implementation_status_counts=dict(Counter(t['implementation_status'] for t in tools)))
    for k in ('scoped','upstream','including_existing_adapters'):
        summary['integration_family_counts'][k]+=1
    require(validate(papers,tools,summary,ledger,registry)==totals() and ledger['reviews'][:-3]==original_reviews,'Catalog population differs')
    after={META[i]:encoded(v) for i,v in [(0,papers),(1,tools),(2,summary),(7,ledger)]}
    require(after[META[7]].startswith(before[META[7]].removesuffix(b'\n  ]\n}\n')+b','),'Changed bytes within preceding reviews')
    reports(before,after,papers,tools,summary)
    after[REGISTRY]=encoded(registry)
    after[COVERAGE]=encoded(dict(tool_id='sbayesr',roles=roles,warnings_and_required_actions=ACTION,
                                 separate_uncredited_use='P105 GCTB 2.0 SBayesS genetic architecture',new_family_credit=1,new_primary_reviews=3))
    after[PROOF]=encoded(dict(status='SOURCE_REVIEWED_GCTB_R_RC_SCORING',totals=totals(),canonical_json_sha256=PINS,
                              previous_checksum_manifest_sha256=PREVIOUS_SUM,whole_goal_complete=False,
                              raw_edition_fields_preserved=True,author_cohorts_reproduced=False))
    sums=checksums(before[SUMS])
    for n,raw in after.items():
        if n.startswith(DATA+'/'):
            sums[Path(n).name]=identity(raw)['sha256']
    newline='\r\n' if before[SUMS].count(b'\r\n')==before[SUMS].count(b'\n') else '\n'
    after[SUMS]=''.join(d+'  '+n+newline for n,d in sorted(sums.items())).encode()
    return after


def run(root,cache,apply):
    require(not apply or cache is not None,'An initial admission requires a full frozen XML replay')
    roles,reviews=paper_roles(root,cache)
    before,registry=predecessor(root)
    after=transition(root,before,registry,roles,reviews)
    if apply:
        changed = {Path(n).name for n in after if n.startswith(DATA+'/')}
        verify_sums(root,{n:d for n,d in checksums(before[SUMS]).items() if n not in changed})
        for name,raw in after.items():
            p=root/name
            require((p.read_bytes() if p.exists() else None) in (before.get(name),raw),'Unexpected concurrent edit: '+name)
        for name,raw in after.items():
            path=root/name
            current=path.read_bytes() if path.exists() else None
            if current==raw:
                continue
            require(current==before.get(name),'Concurrent change during admission: '+name)
            path.parent.mkdir(parents=True,exist_ok=True)
            # Same-filesystem rename; rerunning resumes a partially written transition.
            with tempfile.TemporaryDirectory(dir=path.parent) as temp:
                staged=Path(temp)/'candidate'
                staged.write_bytes(raw)
                os.replace(staged,path)
    require(all((root/n).read_bytes()==raw for n,raw in after.items()),'Published catalog differs from reconstructed transition')
    current=checksums(after[SUMS])
    require(len(current)==1017,'Incomplete checksum list')
    verify_sums(root,current)
    return totals()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--xml-cache',type=Path)
    parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    print(json.dumps(run(args.root.resolve(),args.xml_cache,args.apply),indent=2))
