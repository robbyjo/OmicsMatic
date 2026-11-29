# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Four source-use reviews and a native QC component; no Juicer family credit."""
import argparse,copy,html,json,os,re,zipfile
from pathlib import Path
import hicpro_catalog as prior
import juicer_review_source_audit as source
from ascat_catalog import checksums,verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/juicer-qc-component-admission';Q='docs/literature/juicer-qc-component-validation/QUALIFICATION.json'
COVERAGE=DATA+'/juicer-qc-component-coverage.json';PROOF=DATA+'/juicer-qc-component-validation.json'
SCOPE='Four Juicer source-use reviews cover all eight named primary paragraphs. CPU1.6, historical1.5 and unreported pipeline editions remain distinct from Juicer Tools1.19.02. The native Java map-resolution QC component preserves complete endpoint multiplicities, source coordinate/fragment filters, cached duplicate rows, floor thresholds and the actual search path. The exact original fixed-genome search agrees at313650bp over320 evaluations on all8004 generated coverage rows on Windows/Linux; all2004 fresh generated contacts match the original AWK coverage. Sparse original shell errors and zero thresholds withhold estimates. The explicit reference-size profile is a native extension. Complete Juicer processing and downstream Tools remain pending.'
ACTION='Read docs/juicer-map-resolution.md, WARNINGS.md, FAILURE.json and any search-trace.json. The original script fixes its genome size to hg19 even though P195 reports GRCh38; author changes are unestablished. Do not certify the paper QC thresholds from this component, silently change assemblies/coordinates, replace empty AWK output with zero, subset inputs, refresh old identities or infer full Juicer/Arrowhead/HiCCUPS/Pearsons implementation. Unsupported analysis modes mean SKIP3/exit3 with dependent analysis skipped. Invalid, numerical, integrity and capacity failures mean FAIL2/exit2 with no completed estimate. Preserve all original/failed evidence and exact producing JARs. This checkpoint adds zero tool-family credit; Cell Ranger remains excluded and MaxQuant runtime remains skipped/pending.'
NOTICE='250 frozen papers;453 labels;492 provider definitions;2743 observations;2045 reviewed uses and698 pending. There remain190 scoped families (37 native,153 upstream) and242 missing labels. Four reviews and a native QC component add zero tool-family credit. The full250-paper objective remains active.'
NATIVE=['src/main/java/org/jlinalg/omics/contact/JuicerMapResolution.java','src/main/java/org/jlinalg/cli/JuicerMapResolutionCli.java','src/test/java/org/jlinalg/omics/contact/JuicerMapResolutionTest.java','src/test/java/org/jlinalg/cli/JuicerMapResolutionCliTest.java']
CODE=['tools/literature/juicer_qc_catalog.py','tools/literature/test_juicer_qc_catalog.py','docs/juicer-map-resolution.md',Q]+NATIVE+source.SOURCE_FILES+[source.FOLDER+'/'+n for n in ['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json','SOURCE-PROFILE.json']]+['src/main/resources/org/jlinalg/omics/juicer16/'+n for n in ['SOURCE.json','LICENSE-Juicer.txt','original-calculate-map-resolution.sh']]

def totals():
 value=prior.totals();value.update(reviewed_uses=2045,pending_uses=698);return value

def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_NATIVE_JUICER16_QC_COMPONENT_ONLY','Native component qualification differs')
 require(q['original_juicer_source_commit']=='f866383d66f780d98de2c1267703b4d3473f6250'and q['original_script']==dict(bytes=5503,sha256='f8eeff5ba1e277ee912a2bc7bdb7d1f382375fd2ed36478f7b760892c13a7062'),'Original source changed')
 require(q['original_fixed_genome_size']==3137161264 and q['complete_generated_coverage_rows']==8004 and q['original_resolution_bp']==313650 and q['exact_original_search_evaluations']==320,'Complete original search proof differs')
 require(q['complete_fresh_contact_rows']==2004 and q['complete_fresh_coverage_bins']==4 and q['java_tests']==27 and q['native_hosts']==['Linux','Windows'],'Complete native input/test population differs')
 for field in ['exact_original_fresh_AWK_coverage_match','sparse_original_numeric_test_errors_withheld','zero_threshold_withheld','whole_input_capacity_failure_withheld','immutable_saved_input_tampering_withheld','cross_platform_same_producer_recalculation','original_and_failed_evidence_retained','reference_size_profile_explicitly_native_extension']:
  require(q[field]is True,'Missing complete failure-aware/native-extension qualification: '+field)
 for field in ['original_juicer_pipeline_executed','full_juicer_family_implemented','downstream_juicer_tools_implemented','author_qc_thresholds_certified','author_whole_papers_reproduced','saved_scientific_identities_refreshed']:
  require(q[field]is False,'Component proof cannot admit unsupported source/family/paper claims: '+field)
 require(q['new_family_credit']==0 and q['new_native_family_credit']==0 and q['new_source_review_credit']==4,'Component review cannot inflate family credit')

def predecessor(root,before):
 folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/prior.Q)==base['qualification'],'Prior exact HiC-Pro baseline changed')
 require({name:pin(root/name)for name in prior.CODE}==base['sources'],'Prior qualified scientific/review sources changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Prior full metadata population changed');older={name:archive.read(name)for name in META}
 require({name:identity(raw)for name,raw in older.items()}==base['metadata'],'Prior exact metadata bytes changed')
 registry=prior.predecessor(root,older);expected,registry,coverage=prior.transition(root,older,registry,read(root/prior.Q))
 require(before==expected and read(folder/'REGISTRY.json')==registry and read(root/prior.COVERAGE)==coverage and read(root/prior.PROOF)==prior.proof_record(),'Exact preceding190-family transition differs');return registry

def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]]
 require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Complete predecessor arithmetic differs')
 roles={role['paper_id']:copy.deepcopy(role)for role in read(root/source.FOLDER/'ROLES.json')['roles']};reviews=copy.deepcopy(read(root/source.FOLDER/'REVIEW-ENTRIES.json')['reviews']);members=['P101','P102','P109','P195']
 require(sorted(roles)==members and len(reviews)==4,'All four reviewed memberships required');tool=next(t for t in inventory if t['id']=='juicer');require(tool['implementation_status']=='missing'and tool['papers']==members,'Whole Juicer implementation must remain pending')
 for pid,role in roles.items():
  require(role['source_audit_admits_runtime']is False and role['source_review_complete_for_named_contexts']is True and role['paper_wide_completeness_review_open']is True,'Source review cannot independently admit complete science')
  paper=next(p for p in papers if p['paper_id']==pid);use=next(t for t in paper['tools']if t['tool_id']=='juicer');review=next(r for r in reviews if r['pmcid']==paper['pmcid'])
  require(not any(r['pmcid']==paper['pmcid']and r['tool_id']=='juicer'for r in ledger['reviews']),'An existing review would be overwritten')
  require(review['tool_id']=='juicer'and review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']and review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note'],'Original source anchors or reviewed semantics differ')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-expanded-primary-source-census')
 ledger['reviews'].extend(reviews);tool.update(paper_role_qualification=roles,source_review_qualification=source.FOLDER+'/ROLES.json',source_review_status='four-primary-source-role-reviews; full-Juicer-family-pending',native_component_source=NATIVE[0],native_component_cli=NATIVE[1],native_component_qualification=Q,native_component_scope=SCOPE)
 summary.update(reviewed_tool_uses=2045,pending_tool_use_reviews=698,current_effective_registry=FOLDER+'/REGISTRY.json',juicer_native_component_qualification=Q)
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Source review changed full catalog accounting')
 after={META[i]:encoded(v)for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]}
 prefix=('# Current Juicer reviews and native map-resolution QC component\n\n'+NOTICE+'\n\n'+SCOPE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [qualification](../juicer-qc-component-validation/QUALIFICATION.json), [reviewed roles](../juicer-reviewed-source-audit/ROLES.json) and [guide](../../juicer-map-resolution.md). Earlier checkpoints below are historical.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="juicer-qc-component-notice"><h2>Juicer source roles and native QC component</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(SCOPE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="juicer-qc-component-notice"'not in page and'<body>'in page,'Unexpected/repeated report structure')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior complete embedded report changed');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,scope=SCOPE,required_action=ACTION,roles=roles,qualification=Q,new_source_reviews=4,new_family_credit=0,new_native_family_credit=0,complete_juicer_family_pending=True,whole_goal_complete=False)
 return after,copy.deepcopy(registry),coverage

def proof_record():return dict(schema_version=1,status='PASS_FOUR_JUICER_SOURCE_REVIEWS_AND_NATIVE_QC_COMPONENT_NO_FAMILY_CREDIT',totals=totals(),new_family_credit=0,new_native_family_credit=0,new_source_review_credit=4,raw_source_text_published=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact new admission baseline changed');require({name:pin(root/name)for name in CODE}==base['sources'],'Qualified native/review/code bytes changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:require(set(archive.namelist())==set(META),'Complete saved metadata population changed');before={name:archive.read(name)for name in META}
 require({name:identity(raw)for name,raw in before.items()}==base['metadata'],'Saved metadata bytes changed');registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/name).read_bytes()==raw for name,raw in after.items()),'Catalog is not the exact qualified component/review transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record(),'Coverage/registry/proof changed')
 old_papers,new_papers=[json.loads(v)for v in [before[META[0]],after[META[0]]]];verify_fixed_cohort(root,root/DATA,new_papers);allowed={'use_summary','implementation_scope_note','supporting_evidence','review_status','evidence_selection'}
 for old,new in zip(old_papers,new_papers,strict=True):
  require({k:v for k,v in old.items()if k!='tools'}=={k:v for k,v in new.items()if k!='tools'},'Frozen paper identities changed')
  for a,b in zip(old['tools'],new['tools'],strict=True):require(a==b if a['tool_id']!='juicer'else{k:v for k,v in a.items()if k not in allowed}=={k:v for k,v in b.items()if k not in allowed},'Original or unrelated extracted observations changed')
 old_inventory,new_inventory=[json.loads(v)for v in [before[META[1]],after[META[1]]]];extra={'paper_role_qualification','source_review_qualification','source_review_status','native_component_source','native_component_cli','native_component_qualification','native_component_scope'}
 for a,b in zip(old_inventory,new_inventory,strict=True):require(a==b if a['id']!='juicer'else a=={k:v for k,v in b.items()if k not in extra},'Implementation credit or unrelated inventory changed')
 old_reviews,new_reviews=[json.loads(v)['reviews']for v in [before[META[7]],after[META[7]]]];require(new_reviews[:len(old_reviews)]==old_reviews and len(new_reviews)==len(old_reviews)+4,'Original review prefix changed')
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(COVERAGE).name,Path(PROOF).name},'Checksum population differs');changed={Path(name).name for name in META if name.startswith(DATA+'/')};require(all(sums[name]==v or name in changed for name,v in previous.items()),'Unrelated checksums changed');verify_sums(root,sums);return totals()

def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission and private receipt paths required');source.audit(root,cache);prior.check(root);before={name:(root/name).read_bytes()for name in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==954,'Complete prior checksum population changed');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for name,raw in before.items():archive.writestr(name,raw)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={name:identity(raw)for name,raw in before.items()},sources={name:pin(root/name)for name in CODE})));(out/'PLAN.json').write_bytes(encoded(dict(before={name:identity(raw)for name,raw in before.items()},after={name:identity(raw)for name,raw in after.items()},totals=totals())))
 for i,(name,raw)in enumerate(after.items()):
  require((root/name).read_bytes()==before[name],'Concurrent catalog edit');stage=out/('stage-'+str(i));stage.write_bytes(raw);os.replace(stage,root/name)
 for name,value in [(FOLDER+'/REGISTRY.json',registry),(COVERAGE,coverage),(PROOF,proof_record())]:(root/name).write_bytes(encoded(value))
 for name in [name for name in META if name.startswith(DATA+'/')]+[COVERAGE,PROOF]:sums[Path(name).name]=pin(root/name)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(value+'  '+name+newline for name,value in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_FOUR_JUICER_REVIEWS_NATIVE_COMPONENT_ZERO_FAMILY_CREDIT',totals=result,checksums=len(sums),whole_goal_complete=False)));return result

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');args=p.parse_args()
 try:
  if args.apply:require(args.private and args.out and args.xml_cache,'Apply requires private evidence, NEW receipt path and complete XML cache');result=apply(args.root.resolve(),args.private.resolve(),args.out.resolve(),args.xml_cache.resolve())
  else:result=check(args.root.resolve())
  print(json.dumps(result,indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete Juicer QC/review catalog admission; preserve original evidence and diagnose before a NEW attempt: '+str(failure))
