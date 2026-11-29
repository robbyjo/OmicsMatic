"""Seven source reviews, one recovered use, one retired angular hit, one family."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import milo_workflow_catalog as prior
import slingshot_review_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/slingshot-workflow-admission';VALIDATION='docs/literature/slingshot-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI=prior.CLI;OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt';RECOVERY=VALIDATION+'/RECOVERED-USE-2.json'
COMPAT=DATA+'/slingshot-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/slingshot-workflow-coverage.json';PROOF=DATA+'/slingshot-workflow-validation.json'
ASSETS=['LOCK.json','SOURCE.json','bind_runtime.py','probe.R','original_guard.R','native_export.R','workflow.R','prepare_runtime.py','graphics_prepare.R','SETUP.md','request-example.json','slingshot_2.10.0.tar.gz','TrajectoryUtils_1.10.1.tar.gz','princurve_2.1.6.tar.gz','DelayedMatrixStats_1.24.0.tar.gz','sparseMatrixStats_1.14.0.tar.gz','dependencies-explicit.txt','LICENSE-Artistic-2.0.txt','LICENSE-GPL-2.txt','LICENSE-GPL-3.txt','LICENSE-DelayedMatrixStats-MIT.txt','LICENSE-sparseMatrixStats-MIT.txt']
CODE=['tools/literature/slingshot_workflow_catalog.py','tools/literature/test_slingshot_workflow_catalog.py','docs/slingshot-tools.md',CLI,OLD_CLI,Q,RECOVERY]+['src/main/java/org/jlinalg/cli/Slingshot'+n+'.java'for n in ['Audit','Request','Runtime','ToolsCli']]+['src/main/java/org/jlinalg/singlecell/SlingshotGeometry.java','src/test/java/org/jlinalg/singlecell/SlingshotGeometryTest.java','src/test/java/org/jlinalg/cli/SlingshotWorkflowTest.java']+['src/main/resources/org/jlinalg/omics/slingshot/'+n for n in ASSETS]+source.SOURCE_FILES+[source.FOLDER+'/'+n for n in source.NAMES+['SOURCE-PROFILE.json']]
CATALOG_TESTS=VALIDATION+'/CATALOG-TESTS.json';CODE.append(CATALOG_TESTS)
NOTE='Unchanged Slingshot2.10.0/TrajectoryUtils1.10.1/princurve2.1.6 fits whole-input lineages and simultaneous principal curves. Java verifies complete finite mean centers, covariances, simple/diagonal/full cluster distances, original positive-distance floor, overlapping initial lineage weights, typed missing-pseudotime assignments and the original convergence objective/stopping rule. Independent unchanged whole-prefix and exact prior-weight default-spline calls establish convergence without hiding the original silent spline fallback. Original iteration-limit, singular, invalid and capacity failures remain failed. Zero total lineage mass makes the original global rank normalizer nonfinite and receives FAIL2; that earlier finite-looking model is retained unreportable. Ordinary per-lineage structural NA remains preserved. Mean modes only; full-covariance Java reciprocal1-norm condition>=1e-10. Original internal weight-mask rules and curve approximation are retained. Only P073 reports Slingshot2.10.0; other editions/commands are unreported. No independent MST/spline refit, raw-RDS/plot-pixel decode, tradeSeq, downstream dynamic-expression tests, biological accuracy or whole-paper equivalence is certified. Three Azimuth source uses are reviewed but its runtime remains pending; P018 azimuth was an angular coordinate.'
ACTION='Read docs/slingshot-tools.md, WARNINGS.md, input-view.json, all original-stage diagnostics, convergence.json and process stderr. Missing/forbidden/unqualified prerequisites: SKIP3/exit3; skip dependent analysis and prepare a permitted exact private profile using exported setup. Warm graphics/font caches only in a NEW UNBOUND runtime before first binding. Invalid, capacity, numerical/integrity failure or unproven convergence: FAIL2/exit2; no complete requested result. Preserve every original input, failed/partial model and actual producing JAR/driver class. Diagnose before NEW output without source patches, external input subsets, identifier/nonfinite-input repairs, silent parameter changes or old-identity refreshes. Original structural pseudotime NA and weight-update mask rules remain explicit. Cell Ranger is excluded; MaxQuant is skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2744 observations;2059 reviewed uses and685 pending. There are194 scoped families(37native,157upstream) and238 missing labels. This checkpoint adds seven primary-use reviews and one scoped upstream family. One missed P165 Slingshot observation is recovered and one P018 angular Azimuth false hit is explicitly retired, so total observations are unchanged. Azimuth remains pending and receives no implementation credit. The full250-paper objective remains active.'

def totals():
 d=prior.totals();d.update(observations=2744,reviewed_uses=2059,pending_uses=685,scoped_families=194,upstream=157,missing_labels=238);return d

def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("milo-tools"))\n            return MiloToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("slingshot-tools"))\n            return SlingshotToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help_anchor=b'            Usage:\n';help_added=b'              java -jar omicsmatic-<version>.jar slingshot-tools --help\n'
 require(before.count(anchor)==1 and before.count(help_anchor)==1 and after==before.replace(anchor,anchor+added,1).replace(help_anchor,help_anchor+help_added,1),'Only the two exact literal Slingshot dispatch/help insertions are allowed')

def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   chunk=b''.join(new[a:b]);require(op=='insert'and i==j,'No scientific source waiver');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Literal Slingshot dispatch/help inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='slingshot',scope='Only literal Slingshot dispatch and help insertions; no scientific waiver or old identity refresh.',paths=[row])

class PriorRoot:
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()

def predecessor(root,before):
 compatibility(root);require(prior.check(PriorRoot(root))==prior.totals(),'Whole qualified predecessor differs');require(before=={n:(root/n).read_bytes()for n in META},'Concurrent predecessor metadata mutation');return read(root/prior.FOLDER/'REGISTRY.json')

def archived_predecessor(root,before):
 view=PriorRoot(root);compatibility(root);prior.compatibility(view);folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Prior archived baseline differs');require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior qualified scientific/source identities differ')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:older={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Prior original metadata bytes differ');registry=prior.archived_predecessor(view,older)
 expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q));require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact predecessor transition differs');return registry

def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_COMPLETE_SLINGSHOT_LINEAGES_CURVES_WORKFLOW'and q['editions']==['2.10.0'],'Scoped original Slingshot qualification absent')
 require(q['java_tests']==18 and q['source_review_tests']==7 and q['original_example_shape']==[140,2]and q['original_tutorial_raw_count_shape']==[750,300]and q['original_tutorial_embedding_shape']==[300,2],'Whole source/test populations differ')
 require(q.get('nonfinite_global_rank_normalizer_refused_FAIL2')is True and q.get('earlier_finite_zero_mass_model_retained_unreportable')is True,'Original globally undefined ranks must not be silently admitted')
 for field in ['current_packaged_build_passed','whole_original140_and_tutorial300_passed','all_successful_complete_native_Windows_Linux_checks_passed','original157_definitions_match','exact_original_convergence_and_default_spline_witnesses_passed','iteration_limit_returned_model_preserved_FAIL2','missing_and_unqualified_prerequisites_SKIPPED3','invalid_singular_and_whole_capacity_FAIL2','tampered_bundle_and_wrong_producer_FAIL2','all_original_inputs_and_source_unchanged','all_actual_scientific_JARs_and_driver_classes_retained','previous_failed_attempts_retained','graphics_caches_prepared_before_new_binding','old_scientific_runtime2_exactly_restored_with_added_cache_archive','no_upstream_source_patches','no_external_input_subsets','no_project_identifier_or_nonfinite_input_repairs','no_silent_parameter_changes','no_old_identity_refresh','development_literature_pages_not_published']:
  require(q.get(field)is True,'Missing actual qualification proof: '+field)
 for field in ['independent_graph_or_spline_refit','independent_raw_RDS_or_plot_pixel_decode','tradeSeq_or_Azimuth_runtime_qualified','whole_paper_reproduced','whole_goal_complete']:require(q.get(field)is False,'Unsupported scope claim: '+field)

def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 entries=read(root/source.FOLDER/'ROLES.json')['roles'];roles={(x['tool_id'],x['paper_id']):x for x in entries};reviews=read(root/source.FOLDER/'REVIEW-ENTRIES.json')['reviews'];expected={('slingshot',p)for p in ['P008','P015','P073','P165']}|{('azimuth',p)for p in ['P123','P187','P213']};require(set(roles)==expected and len(reviews)==7,'Exactly seven independently reviewed positive uses required')
 declarations=read(root/source.FOLDER/'CORRECTIONS.json');definitions=declarations['original_registry_definitions'];recovery=read(root/RECOVERY);anchor=declarations['recovered'][0]['primary_anchor']
 for tool in ['slingshot','azimuth']:require(next(x for x in registry if x['id']==tool)==definitions[tool],'Original source registry differs: '+tool)
 require(recovery['paper_id']=='P165'and recovery['collector']==pin(root/'tools/literature/collect_omics_review.py')and recovery['definition']==definitions['slingshot'],'Recovered primary source/extractor declaration differs')
 new=copy.deepcopy(recovery['use']);require(new['tool_id']=='slingshot'and new['evidence_paragraph_index']==16 and new['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Recovered named Results anchor differs')
 paper=next(x for x in papers if x['paper_id']=='P165');require(not any(x['tool_id']=='slingshot'for x in paper['tools'])and paper['xml_sha256']==recovery['original_XML_sha256'],'Recovery already exists or source XML differs');paper['tools'].append(new);paper['tools'].sort(key=lambda x:x['tool_id'])
 retired=declarations['retired'];require(len(retired)==1 and retired[0]['paper_id']=='P018'and retired[0]['tool_id']=='azimuth'and retired[0]['review_credit']==0 and retired[0]['classification']=='ANGULAR_COORDINATE_NOT_SOFTWARE','Angular retraction lacks explicit zero-credit classification')
 negative=next(x for x in papers if x['paper_id']=='P018');hits=[x for x in negative['tools']if x['tool_id']=='azimuth'];require(hits==[retired[0]['original_observation']]and not any(x['pmcid']==negative['pmcid']and x['tool_id']=='azimuth'for x in ledger['reviews']),'Retired original observation/review status differs');negative['tools']=[x for x in negative['tools']if x['tool_id']!='azimuth']
 bypmc={x['pmcid']:x for x in papers}
 for review in reviews:
  paper=bypmc[review['pmcid']];tool=review['tool_id'];role=roles[(tool,paper['paper_id'])];use=next(x for x in paper['tools']if x['tool_id']==tool)
  require(not any(x['pmcid']==review['pmcid']and x['tool_id']==tool for x in ledger['reviews']),'Prior primary review would be overwritten')
  require(review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']and review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note'],'Positive primary role differs')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='explicit-recovered-Results-use-and-primary-source-review'if paper['paper_id']=='P165'else'individually-reviewed-expanded-primary-source-census')
 ledger['reviews'].extend(reviews)
 sl=next(x for x in inventory if x['id']=='slingshot');az=next(x for x in inventory if x['id']=='azimuth');require(sl['implementation_status']==az['implementation_status']=='missing'and sl['papers']==['P008','P015','P073']and az['papers']==['P018','P123','P187','P213'],'Original missing label membership differs')
 slroles={pid:row for(tool,pid),row in roles.items()if tool=='slingshot'};azroles={pid:row for(tool,pid),row in roles.items()if tool=='azimuth'}
 sl.update(papers=sorted(slroles),paper_count=4,current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/SlingshotToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/SlingshotToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=source.FOLDER+'/ROLES.json',paper_role_qualification=slroles,source_review_status='four-primary-role-reviews; recovered-P165; scoped-original210-lineages-curves-qualified; whole-paper-review-open')
 pattern=declarations['proposed_azimuth_definition']['pattern'];az.update(pattern=pattern,papers=sorted(azroles),paper_count=3,source_review_qualification=source.FOLDER+'/ROLES.json',paper_role_qualification=azroles,source_review_status='three-positive-primary-role-reviews; P018-angular-false-hit-explicitly-retired; runtime-pending; whole-paper-review-open');require(az['implementation_status']=='missing'and az['existing_source']is None,'No Azimuth runtime credit is allowed')
 definition=next(x for x in registry if x['id']=='slingshot');definition.update(current_coverage='upstream-adapter-validated',existing_source=sl['existing_source'],coverage_note=NOTE);next(x for x in registry if x['id']=='azimuth')['pattern']=pattern
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(paper_tool_observations=2744,reviewed_tool_uses=2059,pending_tool_use_reviews=685,current_effective_registry=FOLDER+'/REGISTRY.json',slingshot_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole Slingshot/Azimuth transition arithmetic differs')
 after=dict(before)
 for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(v)
 prefix=('# Current Slingshot workflow and corrected source roles\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../slingshot-tools.md) and [qualification](../slingshot-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="slingshot-workflow-notice"><h2>Current Slingshot workflow and source corrections</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="slingshot-workflow-notice"'not in page and'<body>'in page,'Repeated/unrecognised development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole predecessor embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='slingshot',qualification=Q,source_review=source.FOLDER+'/ROLES.json',scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=7,recovered_observations=1,retired_false_positive_observations=1,retired_observation_review_credit=0,Azimuth_runtime_credit=0,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage

def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_SLINGSHOT_LINEAGES_CURVES_WORKFLOW',qualification=Q,guide='docs/slingshot-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=7,recovered_observations=1,retired_false_positive_observations=1,Azimuth_runtime_credit=0,raw_primary_text_published=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 tests=read(root/CATALOG_TESTS);require(tests['status']=='PASS_SEVEN_SLINGSHOT_CATALOG_TESTS'and tests['tests']==7 and tests['failures']==tests['errors']==0,'Seven catalog preservation/refusal tests required')
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact Slingshot baseline differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified Slingshot source/profile/guide differs')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole archived metadata population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived original metadata differs');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not exact qualified Slingshot/Azimuth transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Whole provider/coverage/proof differs');require(read(root/source.FOLDER/'SOURCE-PROFILE.json')==source.source_profile(root),'Primary review source identity differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in [COMPAT,COVERAGE,PROOF]},'Whole checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated retained checksum differs');verify_sums(root,sums);return totals()

def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission/private receipt required');source.audit(root,cache);before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==965,'Whole predecessor checksum population differs');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for n,v in before.items():z.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all_prior_reviews_preserved=True,original_negative_observation_archived_explicitly=True)))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent catalog mutation');stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 for n,v in [(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(v))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_SLINGSHOT_FAMILY_SEVEN_REVIEWS_ONE_RECOVERY_ONE_ANGULAR_RETRACTION',totals=value,checksums=len(sums),whole_goal_complete=False)));return value

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply needs retained private evidence, NEW receipt and full XML cache');v=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:v=check(a.root.resolve())
  print(json.dumps(v,indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete Slingshot catalog admission; preserve original evidence/identities and diagnose in a NEW attempt: '+str(e))
