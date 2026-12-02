"""Apply or verify the DEPICT source-role update against the preceding GCTB catalog."""
import argparse
from collections import Counter
import copy
import html
import json
import os
from pathlib import Path
import re
import tempfile

import gctb_scoring_catalog as previous
from depict import source_roles
from depict.prepare_release import SHA as RELEASE_SHA
from ascat_catalog import checksums,verify_sums
from catalog_count_invariants import validate

ROOT,DATA,META=previous.ROOT,previous.DATA,previous.META
read,encoded,pin,require=previous.read,previous.encoded,previous.pin,previous.require
FOLDER='docs/literature/depict-rel194'
SOURCE=FOLDER+'/SOURCE-ROLES.json'
QUALIFICATION=FOLDER+'/QUALIFICATION.json'
REGISTRY=FOLDER+'/REGISTRY.json'
COVERAGE=DATA+'/depict-coverage.json'
ENTRY='src/main/java/org/jlinalg/cli/DepictToolsCli.java'
GUIDE='https://github.com/robbyjo/OmicsMatic/blob/main/docs/depict-tools.md'


def totals():
    return dict(previous.totals(),scoped_families=211,upstream=173,reviewed_uses=2106,pending_uses=645,missing_labels=226)


def predecessor(root):
    old,registry=previous.predecessor(root)
    roles,reviews=previous.paper_roles(root,None)
    result=previous.transition(root,old,registry,roles,reviews)
    for name in (previous.REGISTRY,previous.PROOF,previous.COVERAGE):
        require((root/name).read_bytes()==result[name],'Changed previous proof: '+name)
    return result,json.loads(result[previous.REGISTRY])


def qualified(root):
    q=read(root/QUALIFICATION)
    reference=read(root/FOLDER/'REFERENCE-GCS.json')
    require(q['status']=='PASS_DEPICT_REL194_PREPARED_LOCI_ENRICHMENT' and q['source_archive_sha256']==reference['source_sha256']==RELEASE_SHA
            and q['gcs_reference']==reference and reference['full_generation_readback'] and reference['reference_files']==510,
            'Incomplete DEPICT qualification')
    for mode,size in [('tissues',209),('gene-sets',10968)]:
        r=q['comparisons'][mode]
        require(r['mode']==mode and r['complete_unique_terms']==size and r['all_term_annotations_and_top_gene_values_equal']
                and sum(r['original_fdr_bands'].values())==sum(r['packaged_fdr_bands'].values())==size,'Incomplete enrichment comparison')
        checks=q['portable_saved_verification'][mode]
        require(checks['jar_sha256']==q['jar_sha256'] and [c['exit'] for c in checks['checks']]==[0,2,2,0]
                and all(c['expected']==c['exit'] for c in checks['checks']),'Missing saved verification or corruption checks')
    require(q['focused_java_tests']==dict(tests=3,failures=0,errors=0,skipped=0) and set(q['workflow_source_sha256_lf'])>={
        ENTRY,'src/main/java/org/jlinalg/cli/DepictEnrichment.java','src/main/resources/org/jlinalg/omics/depict194/runtime-reference.tsv',
        'tools/literature/depict/original_control.py','tools/literature/depict/compare_enrichment.py','tools/literature/depict/verify_saved_control.py'},
            'Missing test or producing source evidence')
    for name,expected in q['workflow_source_sha256_lf'].items():
        require(previous.identity((root/name).read_bytes().replace(b'\r\n',b'\n'))['sha256']==expected,'Workflow source changed: '+name)
    return read(root/SOURCE)


SCOPES={
    'P035':'Annotation reuse in stratified Genomic SEM. The exact annotation files and their preparation remain unverified. Running enrichment would answer a different question.',
    'P074':'The available release 194 model tests all 10,968 gene sets from prepared loci. The paper reports v1 without a release number. Apply the paper-specific threshold to suitably precise results. Its downstream Jaccard matrix, affinity propagation and Enrichr operations are separate.',
    'P162':'The available v1 rel194 model uses DEPICT gene assignment and tests 209 MeSH tissue or cell-type terms. The published edition matches. The author cohort, locus files, matched background and exact options remain unverified.'}
NOTE='DEPICT v1 rel194 provides original gene-set and tissue/cell enrichment on prepared GWAS loci. Two papers ran enrichment and one reused annotations. The 49-locus public control covers all 10,968 sets and 209 terms.'
ACTION='Exit 3 means skip the dependent analysis and supply the permitted runtime and matched inputs. For exit 2, inspect FAILURE.json and both worker logs, correct the cause, and retry in a new directory. Use completed, verified results. Unseeded background sampling changed the number of gene sets below 1% FDR from 66 to zero between the two public control runs. Preserve the run used for reporting and assess the stability of threshold-based conclusions.'


def transition(root,before,registry,source):
    papers,tools,summary,ledger=[json.loads(before[META[i]]) for i in (0,1,2,7)]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),'Expected the full preceding catalog')
    require(source['papers_checked']==250 and source['positive_paragraphs']==7 and set(source['papers'])==set(SCOPES),'Changed source roles')
    require(not any(r['tool_id']=='depict' for r in ledger['reviews']),'DEPICT reviews already exist')
    registry=copy.deepcopy(registry)
    roles={}
    for paper in papers:
        pid=paper['paper_id']
        uses=[u for u in paper['tools'] if u['tool_id']=='depict']
        require(len(uses)==int(pid in SCOPES),'Unexpected DEPICT membership: '+pid)
        if not uses: continue
        use,record=uses[0],source['papers'][pid]
        i=use['evidence_paragraph_index']
        require(record['pmcid']==paper['pmcid'] and record['doi']==paper['doi'] and record['xml_sha256']==paper['xml_sha256']
                and record['paragraphs'][str(i)]==use['evidence_paragraph_sha256'] and use['version_reported_near_name']==record['original_near_name_version'],'Changed raw anchor: '+pid)
        role=dict(operation=record['role'],reported_edition=record['edition'],available_edition='v1 rel194' if record['direct_DEPICT_execution_reported'] else None,
                  original_execution_reported=record['direct_DEPICT_execution_reported'],remaining_scope=SCOPES[pid],
                  source=SOURCE,qualification=QUALIFICATION if record['direct_DEPICT_execution_reported'] else None,author_cohort_reproduced=False)
        roles[pid]=role
        supporting=[]
        for idx,section in {'P074':[(9,'Results / Prioritization of candidate causal genes'),(68,'Code availability')],
                            'P162':[(15,'Results / Gene pathway and tissue expression enrichment analyses')]}.get(pid,[]):
            supporting.append(dict(paragraph_index=idx,section=section,paragraph_sha256=record['paragraphs'][str(idx)]))
        review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='depict',evidence_paragraph_sha256=use['evidence_paragraph_sha256'],
                    use_summary=record['analysis'],implementation_scope_note=SCOPES[pid],supporting_evidence=supporting)
        ledger['reviews'].append(review)
        use.update(use_summary=record['analysis'],implementation_scope_note=SCOPES[pid],supporting_evidence=supporting,
                   source_role_qualification=role,review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',
                   evidence_selection='individually-reviewed-complete-named-context-census')
    definition=next(t for t in registry if t['id']=='depict')
    tool=next(t for t in tools if t['id']=='depict')
    require(tool['papers']==list(SCOPES) and tool['implementation_status']==definition['current_coverage']=='missing','Changed preceding DEPICT definition')
    definition.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE)
    tool.update(definition,implementation_status=definition['current_coverage'],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note='The original and packaged runs cover the full term populations. Each term retained its annotations and ten reported gene-score fields. See the qualification for the observed P and FDR differences.',
                workflow_qualification=QUALIFICATION,source_review_qualification=SOURCE,paper_role_coverage=SCOPES,paper_role_qualification=roles)
    summary.update(current_effective_registry=REGISTRY,depict_workflow_qualification=QUALIFICATION,reviewed_tool_uses=len(ledger['reviews']),
                   pending_tool_use_reviews=summary['paper_tool_observations']-len(ledger['reviews']),implementation_status_counts=dict(Counter(t['implementation_status'] for t in tools)))
    for k in ('scoped','upstream','including_existing_adapters'): summary['integration_family_counts'][k]+=1
    require(validate(papers,tools,summary,ledger,registry)==totals(),'Changed population after DEPICT admission')
    after={META[i]:encoded(v) for i,v in [(0,papers),(1,tools),(2,summary),(7,ledger)]}
    require(after[META[7]].startswith(before[META[7]].removesuffix(b'\n  ]\n}\n')+b','),'Changed earlier review bytes')
    after[REGISTRY]=encoded(registry)
    after[COVERAGE]=encoded(dict(roles=roles,qualification=QUALIFICATION,source_census=SOURCE,upstream_families_added=1,
                                 direct_software_roles=2,annotation_resource_roles=1,totals=totals(),warnings=ACTION))
    counts='250 papers · 211 validated tool families (38 native, 173 upstream) · 2,106 reviewed uses · 645 pending uses · 226 missing labels'
    notice=('# DEPICT enrichment\n\n'+counts+'.\n\n'+NOTE+'\n\n**Warnings and required actions**\n\n'+ACTION+
            '\n\n[Commands, paper roles and reference restore](../../depict-tools.md)\n\n---\n\n').encode()
    for n in META[3:7]: after[n]=notice+before[n]
    aside=('<aside id="depict-notice" class="azimuth-current-notice"><h2>DEPICT gene-set and tissue enrichment</h2><p>'+counts+'</p><p>'+NOTE+
           '</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong><p>'+html.escape(ACTION)+
           '</p></div><a href="'+GUIDE+'">Commands, paper roles and reference restore</a></aside>')
    for n in META[8:]:
        page=before[n].decode()
        if n==META[8]:
            pattern=r'(<script id="review-data" type="application/json">)(.*?)(</script>)'
            payload=json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace('<','\\u003c')
            page,num=re.subn(pattern,lambda m:m[1]+payload+m[3],page,count=1,flags=re.S)
            require(num==1,'Embedded paper list missing')
            marker="${t.tool_id==='sbayesr'?esc(t.source_role_qualification.model)"
            require(page.count(marker)==1,'Previous edition renderer missing')
            page=page.replace(marker,"${t.tool_id==='depict'?esc(t.tool)+'<br>'+esc(t.source_role_qualification.operation)+'<br>Reported edition: '+esc(t.source_role_qualification.reported_edition??'unreported'):t.tool_id==='sbayesr'?esc(t.source_role_qualification.model)")
            page=page.replace("${t.tool_id==='sbayesr'?'<p>'","${['sbayesr','depict'].includes(t.tool_id)?'<p>'")
        head,body=page.split('<body>',1)
        marker='<site-header root="./"></site-header>'
        require(body.startswith('<aside id="gctb-scoring-notice"') and body.count(marker)==1,'Unrecognized site layout')
        history,content=body.split(marker,1)
        after[n]=(head+'<body>'+aside+'<details id="depict-history"><summary>Earlier catalog notices</summary>'+history+'</details>'+marker+content).encode()
    sums=checksums(before[previous.SUMS])
    for n,raw in after.items():
        if n.startswith(DATA+'/'): sums[Path(n).name]=previous.identity(raw)['sha256']
    newline='\r\n' if before[previous.SUMS].count(b'\r\n')==before[previous.SUMS].count(b'\n') else '\n'
    after[previous.SUMS]=''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode()
    require(len(sums)==1018,'Expected one new checksum entry')
    return after


def run(root,cache,apply):
    source=qualified(root)
    if cache is not None:
        require(json.loads(json.dumps(source_roles.collect(cache)))==source,'DEPICT source replay differs')
    elif apply: raise ValueError('Supply --xml-cache for the initial admission')
    before,registry=predecessor(root)
    after=transition(root,before,registry,source)
    if apply:
        for n,raw in after.items():
            path=root/n
            require((path.read_bytes() if path.exists() else None) in (before.get(n),raw),'Concurrent edit: '+n)
        unchanged={n:d for n,d in checksums(before[previous.SUMS]).items() if DATA+'/'+n not in after}
        verify_sums(root,unchanged)
        for n,raw in after.items():
            path=root/n
            current=path.read_bytes() if path.exists() else None
            if current==raw: continue
            require(current==before.get(n),'Concurrent edit during admission: '+n)
            with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
                staged=Path(tmp)/'candidate'
                staged.write_bytes(raw)
                os.replace(staged,path)
    require(all((root/n).read_bytes()==raw for n,raw in after.items()),'Current catalog differs from the reviewed transition')
    verify_sums(root,checksums(after[previous.SUMS]))
    return totals()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--xml-cache',type=Path)
    p.add_argument('--apply',action='store_true')
    args=p.parse_args()
    print(json.dumps(run(ROOT,args.xml_cache,args.apply),indent=2))
