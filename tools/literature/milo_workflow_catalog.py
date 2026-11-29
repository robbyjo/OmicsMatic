"""Four source reviews, one explicit recovered use and one scoped Milo family."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import celltypist_workflow_catalog as prior
import milo_review_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/milo-workflow-admission';VALIDATION='docs/literature/milo-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI=prior.CLI;OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt';RECOVERY=VALIDATION+'/RECOVERED-USE.json'
COMPAT=DATA+'/milo-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/milo-workflow-coverage.json';PROOF=DATA+'/milo-workflow-validation.json'
ASSETS=['LOCK.json','SOURCE.json','bind_runtime.py','probe.R','original_guard.R','native_export.R','marker_witness.R','workflow.R','SETUP.md','request-example.json','miloR_1.8.1.tar.gz','miloR_2.0.0.tar.gz','dependencies-1.8.1-explicit.txt','dependencies-2.0.0-explicit.txt','LICENSE-miloR-GPL3.txt']
CODE=['tools/literature/milo_workflow_catalog.py','tools/literature/test_milo_workflow_catalog.py','docs/milo-tools.md',CLI,OLD_CLI,Q,RECOVERY]+['src/main/java/org/jlinalg/cli/Milo'+n+'.java'for n in ['Audit','Request','Runtime','ToolsCli']]+['src/main/java/org/jlinalg/singlecell/MiloNeighborhoods.java','src/test/java/org/jlinalg/singlecell/MiloNeighborhoodsTest.java','src/test/java/org/jlinalg/cli/MiloWorkflowTest.java']+['src/main/resources/org/jlinalg/omics/milor/'+n for n in ASSETS]+source.SOURCE_FILES+[source.FOLDER+'/'+n for n in source.NAMES+['SOURCE-PROFILE.json']]
NOTE='Unchanged miloR1.8.1/2.0.0 whole-SCE graph construction, refined centre sampling, sample counts, additive fixed-effect NB/QL abundance, optional sample-aggregated logcounts group markers and plots. Java checks every complete exported binary neighbourhood, sample count, annotation, expression mean and all four source spatial-FDR weightings. Complete500x500 and100x900 original inputs and1024x1200 authored sparse controls remain intact. Library-adjusted k30/prop0.3 existing35-dimensional controls preserve all dimensions for original neighbour-distance FDR while graph/local distances use30. P008 reports no edition and imports a separate precomputed cross-species matching table; that matching is not qualified. Original dense aggregated marker failures remain failed. Raw original sparse marker leaves match the whole function without NA/Inf assignments. No native PCA/UMAP/NB/QL/marker refit, GLMM, exact author environment, biological accuracy or whole-paper equivalence is certified.'
ACTION='Read docs/milo-tools.md, WARNINGS.md, input-view.json, original stage diagnostics, marker-leaf witness and process logs. Missing/forbidden/unqualified prerequisites: SKIP3/exit3 and skip dependent analysis; prepare a permitted exact private runtime using exported setup. Invalid, capacity, numerical/convergence/rank or integrity failures: FAIL2/exit2 and no complete requested result. Preserve all original/failed inputs, outputs, runtimes and actual producing JARs/driver classes. Diagnose before NEW output without upstream patches, external cell/gene subsets, ID/NaN repairs, silent fit changes or old-identity refresh. Original reciprocal-weight assignments and marker NA/Inf assignments are disclosed; requested markers needing numerical assignments are withheld. Cell Ranger remains excluded; MaxQuant remains skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2744 observations;2052 reviewed uses and692 pending. There are193 scoped families(37native,156upstream) and239 missing labels. This checkpoint adds four primary-use reviews, one explicitly recovered P087 MiloR observation and one scoped upstream family, with no separate native-family credit. The full250-paper objective remains active.'
def totals():
 d=prior.totals();d.update(observations=2744,reviewed_uses=2052,pending_uses=692,scoped_families=193,upstream=156,missing_labels=239);return d
def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("celltypist-tools"))\n            return CellTypistToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("milo-tools"))\n            return MiloToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 require(before.count(anchor)==1 and after==before.replace(anchor,anchor+added,1),'Only the exact literal Milo dispatcher insertion is allowed')
def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   chunk=b''.join(new[a:b]);require(op=='insert'and i==j,'No scientific source waiver');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==1 and reverse_delta(after,row)==before,'Literal Milo dispatcher inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='milo',scope='Only literal Milo dispatcher insertion; no scientific waiver or prior identity refresh.',paths=[row])
class PriorRoot:
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()
def predecessor(root,before):
 compatibility(root);require(prior.check(PriorRoot(root))==prior.totals(),'Complete qualified predecessor differs');require(before=={n:(root/n).read_bytes()for n in META},'Concurrent prior metadata change');return read(root/prior.FOLDER/'REGISTRY.json')
def archived_predecessor(root,before):
 view=PriorRoot(root);compatibility(root);prior.compatibility(view);folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Prior archived workflow baseline differs');require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior qualified scientific/source identities differ')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:older={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Prior original metadata bytes differ');registry=prior.archived_predecessor(view,older)
 expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q));require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact predecessor transition differs');return registry
def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_COMPLETE_MILOR_FIXED_EFFECT_WORKFLOW','Complete Milo qualification missing')
 require(q['editions']==['1.8.1','2.0.0']and q['java_tests']==20 and q['source_review_tests']==4 and q['whole_input_shapes']=={'sim_trajectory':[500,500],'sim_discrete':[100,900],'synthetic_sparse':[1024,1200]}and q['packaged_positive_controls']==8 and q['packaged_refusal_controls']==7 and q['original_FDR_edge_cases_per_edition']==9,'Full input/control population differs')
 for field in ['all_packaged_controls_passed','all_complete_native_Windows_Linux_checks_passed','both_sparse_aggregated_marker_models_passed','raw_original_marker_leaves_checked_without_NA_Inf_assignments','dense_original_marker_rank_failures_preserved_FAIL2','existing35_embedding_k30_library_covariate_passed','missing_and_unqualified_prerequisites_SKIPPED3','whole_numeric_capacity_FAIL2','invalid_function_call_contrast_FAIL2','tampered_bundle_and_wrong_producer_FAIL2','all_original_inputs_and_source_unchanged','all_actual_scientific_JARs_and_driver_classes_retained','previous_failed_attempts_retained','no_upstream_source_patches','no_external_cell_or_gene_subsets','no_ID_NaN_or_golden_repairs','no_old_identity_refresh','development_literature_pages_not_published']:
  require(q.get(field)is True,'Missing actual qualification proof: '+field)
 for field in ['native_PCA_UMAP_NB_QL_or_marker_refit','GLMM_or_cross_species_matching_qualified','whole_paper_reproduced','whole_goal_complete']:require(q.get(field)is False,'Unsupported completion/scope claim: '+field)
def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 roles={x['paper_id']:x for x in read(root/source.FOLDER/'ROLES.json')['roles']};reviews=read(root/source.FOLDER/'REVIEW-ENTRIES.json')['reviews'];require(sorted(roles)==['P008','P085','P087','P100']and len(reviews)==4,'Four complete source roles required')
 tool=next(x for x in inventory if x['id']=='milo');require(tool['implementation_status']=='missing'and tool['papers']==['P008','P085','P100'],'Exactly one missing three-use Milo label required')
 recovery=read(root/RECOVERY);declaration=read(root/source.FOLDER/'RECOVERED-OBSERVATION.json');require(recovery['paper_id']=='P087'and recovery['collector']==pin(root/'tools/literature/collect_omics_review.py')and recovery['definition']==declaration['proposed_registry_after'],'Explicit recovered source/extractor proof differs')
 new=copy.deepcopy(recovery['use']);anchor=declaration['recovered'][0]['primary_anchor'];require(new['tool_id']=='milo'and new['matched_text']=='MiloR'and new['evidence_paragraph_index']==57 and new['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Recovered named primary anchor differs')
 paper=next(x for x in papers if x['paper_id']=='P087');require(not any(x['tool_id']=='milo'for x in paper['tools'])and paper['xml_sha256']==recovery['original_XML_sha256'],'Recovered use already exists or primary XML differs');paper['tools'].append(new);paper['tools'].sort(key=lambda x:x['tool_id'])
 for pid,role in roles.items():
  paper=next(x for x in papers if x['paper_id']==pid);use=next(x for x in paper['tools']if x['tool_id']=='milo');review=next(x for x in reviews if x['pmcid']==paper['pmcid']);require(not any(x['pmcid']==paper['pmcid']and x['tool_id']=='milo'for x in ledger['reviews']),'Prior review would be overwritten')
  require(review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']and review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note'],'Original primary role differs')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='explicit-recovered-case-spelling-and-primary-source-review'if pid=='P087'else'individually-reviewed-expanded-primary-source-census')
 ledger['reviews'].extend(reviews);tool.update(pattern=source.FORWARD_PATTERN,papers=sorted(roles),paper_count=4,current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/MiloToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/MiloToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=source.FOLDER+'/ROLES.json',paper_role_qualification=roles,source_review_status='four-primary-role-reviews; recovered-P087; scoped-original181_200-fixed-effect-workflows-qualified; whole-paper-review-open')
 definition=next(x for x in registry if x['id']=='milo');require(definition==declaration['proposed_registry_before'],'Prior Milo definition differs');definition.update(pattern=source.FORWARD_PATTERN,current_coverage='upstream-adapter-validated',existing_source=tool['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(paper_tool_observations=2744,reviewed_tool_uses=2052,pending_tool_use_reviews=692,current_effective_registry=FOLDER+'/REGISTRY.json',milo_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Complete proposed Milo accounting differs')
 after=dict(before)
 for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(v)
 prefix=('# Current original Milo workflows and source reviews\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../milo-tools.md) and [qualification](../milo-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="milo-workflow-notice"><h2>Original Milo workflows</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="milo-workflow-notice"'not in page and'<body>'in page,'Repeated/unrecognised development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior complete embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='milo',qualification=Q,source_review=source.FOLDER+'/ROLES.json',scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=4,recovered_observations=1,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage
def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_MILOR_FIXED_EFFECT_WORKFLOWS',qualification=Q,guide='docs/milo-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=4,recovered_observations=1,raw_source_text_published=False,literature_pages_published=False,whole_goal_complete=False)
def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact Milo baseline differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified Milo source/profile/guide differs')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole archived metadata population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived original metadata differs');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not exact qualified Milo transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Current complete provider/coverage/proof differs');require(read(root/source.FOLDER/'SOURCE-PROFILE.json')==source.source_profile(root),'Primary review source identity differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in [COMPAT,COVERAGE,PROOF]},'Complete checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated retained checksum differs');verify_sums(root,sums);return totals()
def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission/private receipt required');source.audit(root,cache);before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==962,'Complete preceding checksum population differs');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for n,v in before.items():z.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),prior_reviews_and_original_observations_preserved=True)))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent catalog mutation');stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 for n,v in [(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(v))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_MILO_FAMILY_FOUR_SOURCE_REVIEWS_ONE_EXPLICIT_RECOVERY',totals=value,checksums=len(sums),whole_goal_complete=False)));return value
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply needs private evidence, NEW receipt and full XML cache');v=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:v=check(a.root.resolve())
  print(json.dumps(v,indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete Milo catalog admission; preserve original evidence/identities and diagnose in a NEW attempt: '+str(e))
