# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Forward-only three-paper source review; no new FINEMAP runtime/family credit."""
import argparse,copy,html,json,os,re,zipfile
from pathlib import Path
import saige_gene_catalog as prior
import finemap_review_source_audit as source
from ascat_catalog import checksums,verify_sums
from catalog_fixed_cohort import verify_fixed_cohort
from catalog_count_invariants import validate
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/finemap-source-review-admission';COVERAGE=DATA+'/finemap-source-role-coverage.json';PROOF=DATA+'/finemap-source-review-validation.json'
SCOPE='Three complete primary-source FINEMAP usage reviews cover nine named paragraphs, the explicitly reported 1.3.1/1.4 editions, Japanese/UKB dosage LD, in-sample covariate-adjusted LD, same-trait-participant LD and reported causal-count settings. SuSiE consensus, CLPP, external GTEx reuse, author enrichment zero-filling and adaptive locus QC remain distinct. Only source facts are admitted. FINEMAP remains missing for implementation accounting; no original binary was downloaded, installed or executed.'
ACTION='Read each paper-specific scope note. Do not infer unreported seeds, adaptive-refit triggers, commands, genome/allele preparation or LD/sample correspondence. Do not substitute native SuSiE or later FINEMAP for the reported program editions, or fill ordinary FINEMAP omissions with zero. Runtime setup/analysis requires a separate permitted unmodified runtime and acceptance of the original licence, including its indemnification and copying/transfer restrictions; that decision is pending. Missing/forbidden dependencies mean SKIP3 with the dependent analysis skipped; invalid input/process/numerical/integrity/capacity failures mean FAIL2 with no complete result. Preserve all original source, failed attempts and exact producers. Cell Ranger stays excluded and MaxQuant runtime stays skipped/pending. No complete FINEMAP family, full paper, release or literature Pages deployment is admitted here.'
NOTICE='250 frozen paper identities; 453 labels; 492 provider definitions; 2743 observations; 2037 reviewed uses and 706 pending. There are 189 scoped families (37 native, 152 upstream) and 243 missing labels. This checkpoint adds 3 source reviews and 0 tool-family credit. The full 250-paper objective remains active.'
def totals():
 result=prior.totals();result.update(reviewed_uses=2037,pending_uses=706);return result
def predecessor(root,before):
 folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/prior.Q)==base['qualification'],'Prior original gene baseline/qualification differs')
 require({n:pin(root/n)for n in prior.CODE}==base['sources'],'Prior qualified gene source changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Prior metadata population differs');older={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Exact prior metadata before bytes differ')
 registry=prior.predecessor(root,older);expected,registry=prior.transition(root,older,registry,read(root/prior.Q))
 require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact prior 189-family gene transition differs');return registry

def transition(root,before,registry):
 papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in[0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Complete predecessor arithmetic differs');require((len(papers),len(inventory),sum(len(x['tools'])for x in papers),len(ledger['reviews']),len(registry))==(250,453,2743,2034,492),'Prior cohort or review population changed');tool=next(x for x in inventory if x['id']=='finemap');require(tool['implementation_status']=='missing'and tool['papers']==['P136','P157','P220'],'FINEMAP membership or implementation status changed')
 roles={x['paper_id']:copy.deepcopy(x)for x in read(root/source.FOLDER/'ROLES.json')['roles']};reviews=copy.deepcopy(read(root/source.FOLDER/'REVIEW-ENTRIES.json')['reviews']);require(set(roles)==set(tool['papers'])and len(reviews)==3,'Reviewed source population differs')
 for pid,role in roles.items():
  require(role['source_audit_admits_runtime']is False and role['paper_wide_completeness_review_open']is True and role['source_review_complete_for_named_contexts']is True,'Source review cannot admit runtime or whole-paper completion')
  require(role['original_reported_version']==source.ROLES[pid]['reported_version']and role['version_verified_against_complete_primary_method_or_code_availability']is True,'Reported original version changed')
  paper=next(x for x in papers if x['paper_id']==pid);use=next(x for x in paper['tools']if x['tool_id']=='finemap');review=next(x for x in reviews if x['pmcid']==paper['pmcid']);require(not any(x['pmcid']==paper['pmcid']and x['tool_id']=='finemap'for x in ledger['reviews']),'Prior review would be overwritten');require(review['tool_id']=='finemap'and review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256'],'Original selected source pointer/tool differs');require(review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note'],'Reviewed role/ledger semantics differ')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-expanded-primary-source-census')
 ledger['reviews'].extend(reviews);require(len(ledger['reviews'])==2037,'Wrong appended review population');tool.update(paper_role_qualification=roles,source_review_qualification=source.FOLDER+'/ROLES.json',source_review_status='three-primary-source-role-reviews; runtime-family-admission-open');summary.update(reviewed_tool_uses=2037,pending_tool_use_reviews=706,current_effective_registry=FOLDER+'/REGISTRY.json')
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Proposed complete source-review arithmetic differs')
 after={META[i]:encoded(x)for i,x in[(0,papers),(1,inventory),(2,summary),(7,ledger)]};preface='# Current FINEMAP source-use reviews\n\n'+NOTICE+'\n\n'+SCOPE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [reviewed roles](../finemap-reviewed-source-audit/ROLES.json) and [source profile](../finemap-reviewed-source-audit/SOURCE-PROFILE.json). Earlier checkpoints below are historical.\n\n---\n\n'
 for name in META[3:7]:after[name]=preface.encode()+before[name]
 notice='<aside id="finemap-source-review-notice"><h2>Reviewed FINEMAP paper uses</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(SCOPE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="finemap-source-review-notice"'not in page,'Source review already admitted')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior report payload differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  require('<body>'in page,'Source report body boundary differs');after[name]=page.replace('<body>','<body>'+notice,1).encode()
 coverage=dict(schema_version=1,scope=SCOPE,required_action=ACTION,roles=roles,new_source_reviews=3,new_family_credit=0,source_review=source.FOLDER,source_audit_admits_runtime=False,whole_goal_complete=False)
 return after,copy.deepcopy(registry),coverage
def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Admission baseline changed');require(pin(root/'tools/literature/finemap_review_catalog.py')==base['transformer'],'Source-review transformer changed')
 for name,expected in base['source_review_files'].items():require(pin(root/name)==expected,'Reviewed source declaration changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:require(set(archive.namelist())==set(META),'Metadata baseline population changed');before={name:archive.read(name)for name in META}
 require({name:identity(raw)for name,raw in before.items()}==base['metadata'],'Baseline bytes changed');registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry);require(all((root/name).read_bytes()==raw for name,raw in after.items()),'Current catalog is not the exact three-review transition');require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage,'Registry or reviewed coverage changed')
 old_papers,new_papers=json.loads(before[META[0]]),json.loads(after[META[0]]);verify_fixed_cohort(root,root/DATA,new_papers);allowed={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection'}
 for old,new in zip(old_papers,new_papers,strict=True):
  require({k:v for k,v in old.items()if k!='tools'}=={k:v for k,v in new.items()if k!='tools'},'Paper identity changed')
  for a,b in zip(old['tools'],new['tools'],strict=True):require(a==b if a['tool_id']!='finemap'else{k:v for k,v in a.items()if k not in allowed}=={k:v for k,v in b.items()if k not in allowed},'Unrelated or raw extracted observation changed')
 old_tool,new_tool=[next(x for x in json.loads(raw)if x['id']=='finemap')for raw in[before[META[1]],after[META[1]]]];extra={'paper_role_qualification','source_review_qualification','source_review_status'};require(old_tool=={k:v for k,v in new_tool.items()if k not in extra},'Implementation coverage was altered by source review')
 old_ledger,new_ledger=[json.loads(raw)['reviews']for raw in[before[META[7]],after[META[7]]]];require(new_ledger[:len(old_ledger)]==old_ledger and len(new_ledger)==len(old_ledger)+3,'Prior reviews changed');previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(COVERAGE).name,Path(PROOF).name},'Checksum population changed');changed={Path(name).name for name in META if name.startswith(DATA+'/')};require(all(sums[name]==value or name in changed for name,value in previous.items()),'Unrelated checksum changed');verify_sums(root,sums);require(read(root/PROOF)==dict(schema_version=1,status='PASS_THREE_PRIMARY_FINEMAP_SOURCE_REVIEWS_NO_RUNTIME_CREDIT',totals=totals(),source_audit_admits_runtime=False,raw_source_text_published=False,literature_pages_published=False),'Source-review proof changed');return totals()
def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission/evidence paths required');source.audit(root,cache);prior.check(root);before={name:(root/name).read_bytes()for name in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry);previous=(root/DATA/'SHA256SUMS').read_bytes();rows=checksums(previous);require(len(rows)==949,'Prior checksum population changed');verify_sums(root,rows);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for name,raw in before.items():archive.writestr(name,raw)
 source_names=[source.FOLDER+'/'+n for n in['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json','SOURCE-PROFILE.json']]+['tools/literature/finemap_review_roles.py','tools/literature/finemap_review_source_audit.py','tools/literature/test_finemap_review_catalog.py'];(folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),metadata={name:identity(raw)for name,raw in before.items()},previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),transformer=pin(root/'tools/literature/finemap_review_catalog.py'),source_review_files={name:pin(root/name)for name in source_names})));(out/'PLAN.json').write_bytes(encoded(dict(before={name:identity(raw)for name,raw in before.items()},after={name:identity(raw)for name,raw in after.items()},totals=totals())))
 for i,(name,raw)in enumerate(after.items()):
  require((root/name).read_bytes()==before[name],'Concurrent catalog edit');stage=out/('staged-'+str(i));stage.write_bytes(raw);os.replace(stage,root/name)
 (folder/'REGISTRY.json').write_bytes(encoded(registry));(root/COVERAGE).write_bytes(encoded(coverage));(root/PROOF).write_bytes(encoded(dict(schema_version=1,status='PASS_THREE_PRIMARY_FINEMAP_SOURCE_REVIEWS_NO_RUNTIME_CREDIT',totals=totals(),source_audit_admits_runtime=False,raw_source_text_published=False,literature_pages_published=False)))
 for name in[n for n in META if n.startswith(DATA+'/')]+[COVERAGE,PROOF]:rows[Path(name).name]=pin(root/name)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';(root/DATA/'SHA256SUMS').write_bytes(''.join(value+'  '+name+newline for name,value in sorted(rows.items())).encode());result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_FORWARD_ONLY_THREE_FINEMAP_SOURCE_REVIEWS',totals=result)));return result
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply needs private evidence, NEW output and original XML cache');result=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:result=check(a.root.resolve())
  print(json.dumps(result,indent=2))
 except Exception as error:raise SystemExit('FAIL2: no complete FINEMAP source-review catalog admission; preserve evidence and correct the cause: '+str(error))
