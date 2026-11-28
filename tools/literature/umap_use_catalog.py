"""Forward46 verified UMAP use reviews, preserving all prior catalog and runtime evidence."""
import argparse,copy,html,json,os,re,zipfile
from pathlib import Path
import cadd_hierarchy_catalog as prior
from catalog_count_invariants import validate
from ascat_catalog import checksums,verify_sums
from catalog_fixed_cohort import verify_fixed_cohort
from curate_umap_uses import ROWS

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/umap-source-review';Q=FOLDER+'/QUALIFICATION.json';COVERAGE=DATA+'/umap-source-role-coverage.json';PROOF=DATA+'/umap-source-review-validation.json'
CODE=['tools/literature/umap_use_catalog.py','tools/literature/curate_umap_uses.py',ROWS,'src/main/java/org/jlinalg/cli/CellEmbeddingCli.java','src/main/resources/org/jlinalg/omics/cell_embedding.py']
NOTE='Existing umap-learn0.5.12 adapter for supplied PCA coordinates remains scoped and unchanged. All47 currently observed UMAP paper uses now have source-reviewed summaries, including46 newly checked uses. Inputs include genomic MDS, cell expression, methylomes, network TOMs, protein data, supplied graphs and reused coordinates. Hosted Seurat/Scanpy/Pegasus/FlowJo and R umap releases, PAGA/WNN/UMAT graphs, original settings and coordinate reproduction remain separate. No additional implementation family or original runtime qualification is credited.'
ACTION='Read each paper-specific use and scope note. Do not assign host releases or clustering/model parameters to UMAP, infer a fresh fit from reused coordinates, replace a supplied graph with a feature matrix, or rename UMAT. P053 genome-mappability tracks are a separately named source/data candidate, not manifold embeddings. Existing software availability does not establish an author recipe or whole-paper reproduction. Missing exact permitted dependencies remain SKIP3; input, integrity, numerical or capacity failures remain FAIL2 with no complete result. Keep original inputs and failed evidence.'

def totals():
    value=prior.totals();value.update(reviewed_uses=1986,pending_uses=755);return value

def predecessor(root,before):
    folder=root/prior.FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive'],'Prior hierarchy archive differs')
    with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
        require(set(archive.namelist())==set(META),'Prior metadata population differs');older={name:archive.read(name)for name in META}
    registry=prior.predecessor(root,older);expected,registry,_=prior.transition(root,older,registry,read(root/prior.Q));require(before==expected and read(folder/'REGISTRY.json')==registry,'Predecessor hierarchy transition differs');return registry

def transition(root,before,registry,q):
    require(q['status']=='PASS46_UMAP_SOURCE_ROLE_REVIEWS'and q['source_roles']==q['primary_paragraphs']==46 and q['supporting_pointers']==64 and q['explicit_release_roles']==5 and q['new_family_credit']==q['new_observation_credit']==0 and not q['paper_wide_completeness_established']and not q['new_original_runtime_or_native_implementation_qualified']and not q['whole_goal_complete'],'UMAP source-only qualification scope differs')
    require(q['rows']==pin(root/ROWS)and q['curator']==pin(root/'tools/literature/curate_umap_uses.py'),'Curated source rows or exact auditor changed')
    papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Predecessor catalog arithmetic differs')
    papers,inventory,summary,ledger,registry=map(copy.deepcopy,(papers,inventory,summary,ledger,registry));by_paper={p['paper_id']:p for p in papers};rows=read(root/ROWS);proof={p['paper_id']:p for p in q['proof']};require(len(rows)==len(proof)==46,'Incomplete curated UMAP cohort')
    existing={(r['pmcid'],r['tool_id'])for r in ledger['reviews']};pending={(p['paper_id'],u['tool_id'])for p in papers for u in p['tools']if u['tool_id']=='umap'and(p['pmcid'],'umap')not in existing};require(pending=={(r['paper_id'],'umap')for r in rows},'Curated rows do not cover exactly the pending UMAP uses')
    changes=[]
    for row in rows:
        p=by_paper[row['paper_id']];r=row['review'];pr=proof[p['paper_id']];old=next(u for u in p['tools']if u['tool_id']=='umap');selected=pr['selected_tool'];key=(p['pmcid'],'umap')
        require(key not in existing and r['pmcid']==p['pmcid']and r['doi']==p['doi']and row['source_xml_sha256']==p['xml_sha256']==pr['source_xml_sha256'],'Repeated or changed original paper/source identity')
        require(old['evidence_paragraph_index']==row['prior_primary_paragraph']and selected['tool_id']=='umap'and selected['evidence_paragraph_index']==row['primary_paragraph']==pr['primary_paragraph']and selected['evidence_paragraph_sha256']==r['evidence_paragraph_sha256']==pr['primary_sha256'],'Primary paragraph mapping differs')
        require(selected['evidence_selection']=='individually-reviewed-paragraph'and selected['review_status']=='usage-summary-reviewed; paper-wide-completeness-review-open','Review completeness is overstated')
        for field in ['use_summary','implementation_scope_note','version_reported_near_name','usage_context']:require(selected[field]==r[field],'Published reviewed field differs: '+field)
        require(selected.get('supporting_evidence',[])==r.get('supporting_evidence',[])and pr['supporting_pointers']==len(r.get('supporting_evidence',[]))and pr['reported_umap_release']==r['version_reported_near_name']and pr['excluded_homonym_evidence']==row['excluded_homonym_evidence'],'Supporting source or release attribution differs')
        p['tools']=[copy.deepcopy(selected)if u['tool_id']=='umap'else u for u in p['tools']];ledger['reviews'].append(copy.deepcopy(r));existing.add(key);changes.append(dict(paper_id=p['paper_id'],prior_primary=row['prior_primary_paragraph'],reviewed_primary=row['primary_paragraph'],source_xml_sha256=p['xml_sha256'],observed_role=row['observed_role']))
    require(len(changes)==46 and len(ledger['reviews'])==1986,'Review credit differs');tool=next(t for t in inventory if t['id']=='umap');definition=next(t for t in registry if t['id']=='umap')
    require(tool['implementation_status']=='upstream-adapter-validated'and tool['paper_count']==47,'Existing scoped UMAP implementation or membership differs')
    for target in [tool,definition]:target.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/CellEmbeddingCli.java',coverage_note=NOTE)
    tool['source_role_qualification']=Q;summary.update(reviewed_tool_uses=1986,pending_tool_use_reviews=755,current_effective_registry=FOLDER+'/REGISTRY.json',umap_source_role_qualification=Q)
    require(validate(papers,inventory,summary,ledger,registry)==totals(),'Proposed complete catalog arithmetic differs')
    oldpapers=json.loads(before[META[0]]);oldledger=json.loads(before[META[7]]);require(ledger['reviews'][:len(oldledger['reviews'])]==oldledger['reviews'],'Existing reviews changed')
    for old,new in zip(oldpapers,papers,strict=True):
        expected=copy.deepcopy(old)
        if(old['paper_id'],'umap')in pending:expected['tools']=[copy.deepcopy(proof[old['paper_id']]['selected_tool'])if u['tool_id']=='umap'else u for u in old['tools']]
        require(expected==new,'Unrelated paper/source/tool changed')
    after=dict(before)
    for i,value in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
    notice='250 frozen papers;453 named labels;492 provider definitions;2741 observations;1986 reviewed uses and755 pending;186 scoped families(37native,149upstream);246missing labels. This source-only UMAP audit adds46 reviews and zero implementations or observations.'
    preface=('# Current UMAP paper-use audit\n\n'+notice+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [source qualification](../umap-source-review/QUALIFICATION.json) and [guide](../../umap-paper-uses.md). Earlier checkpoints below are historical.\n\n---\n\n').encode()
    for name in META[3:7]:after[name]=preface+before[name]
    aside='<aside id="umap-source-review-notice"><h2>UMAP paper-use source audit</h2><p>'+html.escape(notice)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
    for name in META[8:]:
        page=before[name].decode();require('id="umap-source-review-notice"'not in page and'<body>'in page,'Unexpected or duplicate report structure')
        if name==META[8]:
            match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=oldpapers,tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
        after[name]=page.replace('<body>','<body>'+aside,1).encode()
    coverage=dict(schema_version=1,tool_id='umap',total_observed_uses=47,previously_reviewed_uses=1,new_source_reviews=46,roles=changes,excluded_homonym_candidates=[dict(paper_id=r['paper_id'],evidence=r['excluded_homonym_evidence'])for r in rows if r['excluded_homonym_evidence']],new_family_credit=0,new_observation_credit=0,whole_paper_reproduced=False,whole_goal_complete=False)
    return after,registry,coverage

def proof_record():return dict(schema_version=1,status='PASS_UMAP46_SOURCE_REVIEW_CATALOG_ADMISSION',totals=totals(),new_source_reviews=46,new_family_credit=0,new_observation_credit=0,original_runtime_reexecuted=False,scientific_inputs_models_or_implementation_statuses_changed=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
    folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/Q)==base['qualification'],'UMAP source-review baseline or qualification differs')
    require({name:pin(root/name)for name in CODE}==base['sources'],'UMAP source auditor, review rows, transformer or described existing implementation changed')
    with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
        require(set(archive.namelist())==set(META),'Baseline metadata population differs');before={name:archive.read(name)for name in META}
    require({name:identity(raw)for name,raw in before.items()}==base['metadata'],'Exact predecessor bytes differ');registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q))
    require(all((root/name).read_bytes()==raw for name,raw in after.items()),'Saved catalog differs from complete UMAP source transition');require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record(),'Saved effective registry, coverage or proof differs')
    require(validate(*[json.loads(after[META[i]])for i in [0,1,2,7]],registry)==totals(),'Saved final complete catalog arithmetic differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
    old=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());current=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(current)==set(old)|{Path(COVERAGE).name,Path(PROOF).name},'Checksum population differs');allowed={Path(name).name for name in META if name.startswith(DATA+'/')};require(all(current[name]==value or name in allowed for name,value in old.items()),'Unrelated historical checksum changed');verify_sums(root,current);return totals()

def apply(root,private,out):
    require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'Use NEW catalog admission/evidence paths');prior.check(root)
    qfile=private/'umap-source-audit-2/QUALIFICATION.json';q=read(qfile);before={name:(root/name).read_bytes()for name in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,q);previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==937,'Expected complete937-entry predecessor checksums');verify_sums(root,sums)
    out.mkdir();folder=root/FOLDER;folder.mkdir();(root/Q).write_bytes(encoded(q))
    with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
        for name,raw in before.items():archive.writestr(name,raw)
    (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={name:identity(raw)for name,raw in before.items()},qualification=pin(root/Q),sources={name:pin(root/name)for name in CODE})))
    (out/'PLAN.json').write_bytes(encoded(dict(before={name:identity(raw)for name,raw in before.items()},after={name:identity(raw)for name,raw in after.items()},totals=totals(),new_source_reviews=46,new_implementations=0)))
    for i,(name,raw)in enumerate(after.items()):
        require((root/name).read_bytes()==before[name],'Concurrent metadata edit: '+name)
        if raw!=before[name]:stage=out/('stage-'+str(i));stage.write_bytes(raw);os.replace(stage,root/name)
    (folder/'REGISTRY.json').write_bytes(encoded(registry));(root/COVERAGE).write_bytes(encoded(coverage));(root/PROOF).write_bytes(encoded(proof_record()))
    for name in [n for n in META if n.startswith(DATA+'/')]+[COVERAGE,PROOF]:sums[Path(name).name]=pin(root/name)['sha256']
    newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(value+'  '+name+newline for name,value in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');actual=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_UMAP46_SOURCE_REVIEW_CATALOG_ADMISSION',totals=actual,checksums=len(sums),new_implementation_credit=0)));return actual

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--apply',action='store_true');args=parser.parse_args()
    try:
        if args.apply:require(args.private is not None and args.out is not None,'Retained source audit and NEW evidence output required');result=apply(args.root.resolve(),args.private.resolve(),args.out.resolve())
        else:result=check(args.root.resolve())
        print(json.dumps(result,indent=2))
    except Exception as failure:raise SystemExit('FAIL2: no complete UMAP source-review admission; retain evidence and correct the named source/counter/integrity cause: '+str(failure))
