"""Forward frozen-source STAR/STARsolo decisions without adding implementation credit."""
import argparse,copy,html,json,os,re,zipfile
from pathlib import Path
import umap_use_catalog as prior
from curate_star_uses import ROWS,PATTERNS
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/star-source-review';Q=FOLDER+'/QUALIFICATION.json'
COVERAGE=DATA+'/star-source-role-coverage.json';PROOF=DATA+'/star-source-review-validation.json'
CODE=['tools/literature/star_source_catalog.py','tools/literature/curate_star_uses.py',ROWS,'src/main/java/org/jlinalg/cli/StarToolsCli.java']
STAR_NOTE='All50 current STAR paper-family observations have source-reviewed roles. Existing STAR2.7.11b typed bulk alignment/index/GeneCounts and two-pass qualification remains unchanged. Roles include standalone bulk/full-length reads, embedded Cell Ranger/Space Ranger alignments, personalized genomes, cohort junction reuse and distinct chimeric pipelines. STARsolo barcode/UMI counting, historical executables/settings and whole-paper pipelines are not established by bulk alignment.'
SOLO_NOTE='All8 current STARsolo observations have source-reviewed roles, including STAR solo/STARSolo/STARSOLO spelling recovery. Barcode/UMI counting, GeneFull, spliced/unspliced/ambiguous matrices, cell filtering and built-in WASP require a genuine separate STARsolo integration; the existing bulk STAR adapter does not supply them. STARsolo remains missing and receives zero integration credit.'
ACTION='Read each paper-specific role and scope. P024/P104 name STAR solo and are reclassified from bulk STAR; P160/P161/P192 add3 STARsolo observations; P117 names the steroidogenic STAR gene and is excluded from software counts. Keep P192 bulk and single-nucleus cohorts/assemblies/releases separate. Never replace P160\'s unresolved %s parameter, transfer host releases to aligners, infer unreported barcode designs or equate expression/fusion/variant workflows with bulk GeneCounts. Exact unavailable or forbidden prerequisites are SKIP3; source/integrity/numerical/capacity failures are FAIL2 with no complete result. Preserve original inputs and failed evidence.'

def totals():
 value=prior.totals();value.update(observations=2743,reviewed_uses=2034,pending_uses=709);return value

def predecessor(root,before):
 folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/prior.Q)==base['qualification'],'Predecessor UMAP evidence differs')
 require({n:pin(root/n)for n in prior.CODE}==base['sources'],'Predecessor UMAP frozen source differs')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Predecessor metadata population differs');older={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Predecessor archived bytes differ')
 registry=prior.predecessor(root,older);expected,registry,_=prior.transition(root,older,registry,read(root/prior.Q))
 require(before==expected and read(folder/'REGISTRY.json')==registry,'Complete predecessor UMAP transition differs');return registry

def transition(root,before,registry,q):
 require(q['status']=='PASS48_STAR_AND_STARSolo_SOURCE_REVIEWS_ONE_GENE_HOMONYM_EXCLUSION'and q['source_roles']==48 and q['new_observations']==3 and q['reclassified_observations']==2 and q['excluded_false_observations']==1 and q['new_family_credit']==0 and not q['original_runtime_reexecuted']and not q['paper_wide_completeness_established']and not q['whole_goal_complete'],'STAR source-only qualification scope differs')
 require(q['rows']==pin(root/ROWS)and q['curator']==pin(root/'tools/literature/curate_star_uses.py')and q['named_patterns']==PATTERNS,'Source decisions/auditor/name patterns differ')
 papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]]
 require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Predecessor complete arithmetic differs')
 papers,inventory,summary,ledger,registry=map(copy.deepcopy,(papers,inventory,summary,ledger,registry))
 by_paper={p['paper_id']:p for p in papers};rows=read(root/ROWS);existing={(r['pmcid'],r['tool_id'])for r in ledger['reviews']}
 pending={(p['paper_id'],'star')for p in papers for u in p['tools']if u['tool_id']=='star'and(p['pmcid'],'star')not in existing}
 require(len(pending)==46 and {(r['paper_id'],r['prior_tool_id'])for r in rows if r['prior_tool_id']}==pending,'Exactly46 pending source decisions required')
 proof={(r['paper_id'],r['selected_tool']['tool_id']):r for r in q['proof']};excluded={r['paper_id']:r for r in q['excluded']}
 require(len(rows)==49 and len(proof)==48 and set(excluded)=={'P117'},'Complete source proof/decision population differs')
 allowed={}
 for row in rows:
  p=by_paper[row['paper_id']];require(p['xml_sha256']==row['source_xml_sha256'],'Frozen source identity changed')
  if row['prior_tool_id']:
   old=next(u for u in p['tools']if u['tool_id']==row['prior_tool_id'])
   require(old['evidence_paragraph_index']==row['prior_primary_paragraph']and(p['pmcid'],old['tool_id'])not in existing,'Predecessor observation changed or an old review would be removed')
   p['tools']=[u for u in p['tools']if u['tool_id']!=row['prior_tool_id']]
  if row['excluded_homonym']:
   require(row['paper_id']=='P117'and row['evidence']==excluded['P117']['evidence']and row['exclusion_reason']==excluded['P117']['reason'],'Gene-homonym exclusion differs');allowed[(p['paper_id'],'star')]=None;continue
  r=row['review'];pr=proof[(p['paper_id'],r['tool_id'])];selected=pr['selected_tool'];key=(p['pmcid'],r['tool_id'])
  require(key not in existing and not any(u['tool_id']==r['tool_id']for u in p['tools']),'Repeated observation or review')
  require(r['pmcid']==pr['pmcid']==p['pmcid']and r['doi']==pr['doi']==p['doi']and pr['source_xml_sha256']==p['xml_sha256'],'Paper/source identity differs')
  require(pr['prior_tool_id']==row['prior_tool_id']and pr['prior_primary_paragraph']==row['prior_primary_paragraph']and pr['primary_paragraph']==selected['evidence_paragraph_index']==row['primary_paragraph']and pr['new_observation']==row['new_source_role']and pr['observed_role']==row['observed_role'],'Source role or before/after pointer differs')
  require(selected['review_status']=='usage-summary-reviewed; paper-wide-completeness-review-open'and selected['evidence_selection']=='individually-reviewed-paragraph'and selected['evidence_paragraph_sha256']==r['evidence_paragraph_sha256'],'Source completeness/primary attribution differs')
  for field in ['use_summary','implementation_scope_note','version_reported_near_name','usage_context']:
   require(selected[field]==r[field],'Reviewed source field differs: '+field)
  for field in ['supporting_evidence','workflow_context_evidence']:
   require(selected.get(field,[])==r.get(field,[]),'Reviewed supporting source differs: '+field)
  p['tools'].append(copy.deepcopy(selected));ledger['reviews'].append(copy.deepcopy(r));existing.add(key)
  if row['prior_tool_id']:allowed[(p['paper_id'],row['prior_tool_id'])]=selected
  else:allowed[(p['paper_id'],r['tool_id'])]=selected
 require(len(ledger['reviews'])==2034,'New review credit differs')
 for tool in inventory:
  if tool['id']not in PATTERNS:continue
  tool['papers']=[p['paper_id']for p in papers if any(u['tool_id']==tool['id']for u in p['tools'])];tool['paper_count']=len(tool['papers']);tool['pattern']=PATTERNS[tool['id']]
  tool.update(coverage_note=STAR_NOTE if tool['id']=='star'else SOLO_NOTE,source_role_qualification=Q,
              source_roles_reviewed=sum(r['tool_id']==tool['id']for r in ledger['reviews']),source_role_validation_note='48 new reviewed roles;2 STAR-to-STARsolo relabels;3 recovered observations;1 gene-homonym exclusion. Zero new implementation credit.')
  require(tool['source_roles_reviewed']==tool['paper_count']==(50 if tool['id']=='star'else 8),'Complete current STAR/STARsolo role coverage differs')
 for definition in registry:
  if definition['id']in PATTERNS:definition.update(pattern=PATTERNS[definition['id']],coverage_note=STAR_NOTE if definition['id']=='star'else SOLO_NOTE)
 summary.update(paper_tool_observations=2743,reviewed_tool_uses=2034,pending_tool_use_reviews=709,current_effective_registry=FOLDER+'/REGISTRY.json',star_source_role_qualification=Q)
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Proposed complete source/catalog arithmetic differs')
 for tool in inventory:
  members=[p['paper_id']for p in papers if any(u['tool_id']==tool['id']for u in p['tools'])]
  require(tool['papers']==members and tool['paper_count']==len(members),'Complete inventory paper membership differs: '+tool['id'])
 oldpapers=json.loads(before[META[0]]);oldledger=json.loads(before[META[7]])
 require(ledger['reviews'][:len(oldledger['reviews'])]==oldledger['reviews'],'Any previously reviewed use changed')
 for old,new in zip(oldpapers,papers,strict=True):
  require({k:v for k,v in old.items()if k!='tools'}=={k:v for k,v in new.items()if k!='tools'},'Frozen cohort fields changed')
  oldtools={t['tool_id']:t for t in old['tools']};newtools={t['tool_id']:t for t in new['tools']}
  for tool_id in set(oldtools)|set(newtools):
   if oldtools.get(tool_id)!=newtools.get(tool_id):require((old['paper_id'],tool_id)in allowed or old['paper_id']in {'P024','P104'}and tool_id=='starsolo','Unrelated paper-tool record changed')
 oldinventory={t['id']:t for t in json.loads(before[META[1]])}
 require(all(t==oldinventory[t['id']]for t in inventory if t['id']not in PATTERNS),'Unrelated named-tool inventory changed')
 after=dict(before)
 for i,value in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
 notice='250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;186 scoped families(37native,149upstream);246missing labels. STAR source correction adds48 reviews and zero implementations;3 recovered observations,2 relabels and1 gene-homonym exclusion yield a net2 additional observations.'
 preface=('# Current STAR and STARsolo source audit\n\n'+notice+'\n\n'+STAR_NOTE+'\n\n'+SOLO_NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [source qualification](../star-source-review/QUALIFICATION.json) and [current paper roles](../../star-paper-uses.md). All earlier checkpoints and original extraction tables below are historical; use the current papers.json, tool-inventory.json and role guide for corrected memberships.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=preface+before[name]
 aside='<aside id="star-source-review-notice"><h2>STAR and STARsolo source audit</h2><p>'+html.escape(notice)+'</p><p>'+html.escape(STAR_NOTE)+'</p><p>'+html.escape(SOLO_NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="star-source-review-notice"'not in page and'<body>'in page,'Unexpected or repeated report structure')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
   require(match and json.loads(match[2])==dict(papers=oldpapers,tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior embedded complete report differs')
   payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tools=dict(star=dict(total_observed_uses=50,new_source_reviews=43),starsolo=dict(total_observed_uses=8,new_source_reviews=5)),roles=q['proof'],excluded=q['excluded'],new_observations=3,reclassified_observations=2,excluded_false_observations=1,new_family_credit=0,whole_goal_complete=False)
 return after,registry,coverage

def proof_record():return dict(schema_version=1,status='PASS_STAR_STARSolo_SOURCE_REVIEW_CATALOG_CORRECTION',totals=totals(),new_source_reviews=48,new_observations=3,reclassified_observations=2,excluded_false_observations=1,new_family_credit=0,original_runtime_reexecuted=False,scientific_inputs_models_or_implementation_statuses_changed=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/Q)==base['qualification'],'STAR source-review baseline/qualification differs')
 require({n:pin(root/n)for n in CODE}==base['sources'],'Frozen STAR auditor/rows/transformer or existing alignment implementation changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Baseline metadata population differs');before={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Exact predecessor metadata bytes differ')
 registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q))
 require(all((root/n).read_bytes()==v for n,v in after.items()),'Saved final source-corrected catalog differs')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record(),'Saved registry/source coverage/proof differs')
 require(validate(*[json.loads(after[META[i]])for i in [0,1,2,7]],registry)==totals(),'Saved final complete arithmetic differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 old=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());current=checksums((root/DATA/'SHA256SUMS').read_bytes())
 require(set(current)==set(old)|{Path(COVERAGE).name,Path(PROOF).name},'Checksum population differs')
 allowed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(current[n]==v or n in allowed for n,v in old.items()),'Unrelated retained checksum changed');verify_sums(root,current);return totals()

def apply(root,private,out):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'Use NEW owned source admission/evidence paths');prior.check(root)
 q=read(private/'star-source-audit-1/QUALIFICATION.json');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,q)
 previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==939,'Expected complete939-entry predecessor checksums');verify_sums(root,sums)
 out.mkdir();folder=root/FOLDER;folder.mkdir();(root/Q).write_bytes(encoded(q))
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for n,v in before.items():archive.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},qualification=pin(root/Q),sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals())))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent metadata edit; preserve changes: '+n)
  if v!=before[n]:stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 (folder/'REGISTRY.json').write_bytes(encoded(registry));(root/COVERAGE).write_bytes(encoded(coverage));(root/PROOF).write_bytes(encoded(proof_record()))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS')
 actual=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_STAR_SOURCE_REVIEW_CORRECTION_CATALOG_ADMISSION',totals=actual,checksums=len(sums),new_implementation_credit=0)));return actual

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--apply',action='store_true');args=parser.parse_args()
 try:
  if args.apply:require(args.private is not None and args.out is not None,'Retained source proof and NEW evidence output required');result=apply(args.root.resolve(),args.private.resolve(),args.out.resolve())
  else:result=check(args.root.resolve())
  print(json.dumps(result,indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete STAR source-review admission; retain evidence and resolve the named source/counter/integrity cause: '+str(failure))
