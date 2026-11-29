"""One original scDblFinder family and three individually verified source uses."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import mungesumstats_workflow_catalog as prior
import scdblfinder_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/scdblfinder-workflow-admission';VALIDATION='docs/literature/scdblfinder-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI=prior.CLI;OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt';SOURCE_REVIEW='docs/literature/scdblfinder-source-audit/SOURCE-REVIEW.json'
COMPAT=DATA+'/scdblfinder-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/scdblfinder-workflow-coverage.json';PROOF=DATA+'/scdblfinder-workflow-validation.json';CATALOG_TESTS=VALIDATION+'/CATALOG-TESTS.json'
ARCHIVE='scDblFinder-4088b789d305eb2fd43b6f64e6d4b573834a95ea.tar.gz'
ASSETS=['LOCK.json','SOURCE.json','bind_runtime.py','probe.R','original_guard.R','native_export.R','workflow.R','prepare_runtime.py','SETUP.md','request-example.json',ARCHIVE,'dependencies-explicit.txt','LICENSE-GPL-3.0.txt']
FIXTURES=['thresholds.f64','cluster-counts.f64','global-rates.f64','neighbors.f64','PROVENANCE.json']
CODE=['tools/literature/scdblfinder_workflow_catalog.py','tools/literature/test_scdblfinder_workflow_catalog.py','tools/literature/scdblfinder_source_audit.py','tools/literature/test_scdblfinder_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py','tools/literature/scdblfinder1234/OriginalNumerics.R','docs/scdblfinder-tools.md',CLI,OLD_CLI,Q,CATALOG_TESTS,SOURCE_REVIEW,VALIDATION+'/NATIVE-NUMERICS.json']+['src/main/java/org/jlinalg/cli/ScDblFinder'+n+'.java'for n in ['Audit','Request','Runtime','ToolsCli']]+['src/main/java/org/jlinalg/singlecell/ScDblFinderMath.java','src/test/java/org/jlinalg/singlecell/ScDblFinderMathTest.java','src/test/java/org/jlinalg/singlecell/ScDblFinderOriginalMathTest.java','src/test/java/org/jlinalg/cli/ScDblFinderWorkflowTest.java']+['src/main/resources/org/jlinalg/omics/scdblfinder/'+n for n in ASSETS]+['src/test/resources/org/jlinalg/singlecell/scdblfinder/'+n for n in FIXTURES]
CODE += [VALIDATION+'/ARTIFICIAL-ID-FINDING.json',VALIDATION+'/OPTION-NAME-FINDING.json',VALIDATION+'/INPUT-CONTRACT-COMPATIBILITY.json']
NOTE='Unchanged scDblFinder 1.23.4 performs RNA doublet detection on a complete supplied trusted SingleCellExperiment RDS, using original xgb/default processing and split-by-sample behavior. Whole inputs, all observed/artificial result rows, raw RDS/TSV, thresholds, warnings and actual producers are retained. Native Java checks every exported finite score, strict original score>threshold class relation, complete observed-cell identity, inclusive observed/artificial diagnostics, sample-weighted rate summaries and available cluster-pair expectations. Optional explicit KEEP_BELOW and EXCLUDE_ABOVE masks preserve their equality differences and never remove rows or replace original classes. The complete R4.4.3 profile and all81 original ordinary/S4 definitions are checked. P046 reports1.23.4; P049/P228 editions, complete commands and sample assignments remain unreported. Independent classifier/threshold-optimizer/forest reconstruction, raw-RDS decoding, biological error-rate estimation, Cell Ranger/CellBender, downstream Seurat/Harmony and whole-paper reproduction are not established. The source table return does not contain fitted XGBoost forests. Missing/forbidden/unqualified prerequisites skip with SKIP3; invalid data, capacity, numerical/convergence, nonfinite or integrity failure remains FAIL2.'
ACTION='Read docs/scdblfinder-tools.md, exported SETUP.md, WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json, effective-arguments.json and process stderr. Install the complete exact private profile only where permitted; otherwise ask the administrator and skip dependent analysis. Supply original complete counts, IDs and explicit sample/cluster choices. Preserve all original/partial/failed results and actual producing JARs/driver classes. Diagnose before NEW output; no upstream patches, external input subsets, identifier/nonfinite repairs, silent settings changes or old saved-identity refreshes. Cell Ranger remains excluded; MaxQuant remains skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2744 observations;2063 reviewed uses and681 pending. There are196 scoped families(37native,159upstream) and236 missing labels. This checkpoint adds three primary-use reviews and one scoped upstream family. Native numerical components receive no separate family credit. The full250-paper goal remains active.'
VALID_CASES={'whole-original-default','whole-explicit-clusters','whole-auto-clusters','whole-sample-split','whole-sample-cluster-split','whole-upstream-test-clusters-samples','whole-upstream-test-random-samples','whole-original-homotypic-enabled','whole-explicit-rate-sd','whole-authored-expected-counts'}
REFUSAL_CASES={'missing-runtime','unknown-edition','missing-input','nonfinite-count','negative-count','duplicate-cell-id','not-sce','missing-sample-column','model-row-capacity','numeric-capacity','cluster-product-capacity'}
def totals():
 d=prior.totals();d.update(reviewed_uses=2063,pending_uses=681,scoped_families=196,upstream=159,missing_labels=236);return d
def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("mungesumstats-tools"))\n            return MungeSumstatsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 addition=b'        if (arguments.length > 0 && arguments[0].equals("scdblfinder-tools"))\n            return ScDblFinderToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help_anchor=b'              java -jar omicsmatic-<version>.jar mungesumstats-tools --help\n';help_add=b'              java -jar omicsmatic-<version>.jar scdblfinder-tools --help\n'
 require(before.count(anchor)==before.count(help_anchor)==1 and after==before.replace(anchor,anchor+addition,1).replace(help_anchor,help_anchor+help_add,1),'Only literal scDblFinder dispatch/help insertions are allowed')
def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   chunk=b''.join(new[a:b]);require(op=='insert'and i==j,'No scientific source waiver');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Literal dispatch inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='scdblfinder',scope='Only literal dispatch/help insertions; no scientific waiver or old identity refresh.',paths=[row])
class PriorRoot:
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()
def predecessor(root,before):
 compatibility(root);require(prior.check(PriorRoot(root))==prior.totals(),'Whole qualified predecessor differs');require(before=={n:(root/n).read_bytes()for n in META},'Concurrent metadata mutation');return read(root/prior.FOLDER/'REGISTRY.json')
def archived_predecessor(root,before):
 view=PriorRoot(root);compatibility(root);prior.compatibility(view);folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Archived predecessor differs');require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior scientific/source identities differ')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:older={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Prior original metadata differs');registry=prior.archived_predecessor(view,older);expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q));require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact predecessor transition differs');return registry
def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_COMPLETE_ORIGINAL_SCDBLFINDER_WORKFLOW'and q['editions']==['1.23.4'],'Original qualification missing')
 require(q['java_tests']==24 and q['source_review_tests']==5 and q['original_reference_cases']==1183 and q['finite_numerical_comparisons']==10758 and q['expected_undefined_original_results_refused']==13 and q['exact_cluster_pair_index_checks']==11772,'Whole original numerical/source test population differs')
 require(set(q['valid_original_workflows'])==VALID_CASES and set(q['expected_refusal_controls'])==REFUSAL_CASES,'Complete requested workflow/refusal population differs')
 for field in ['original_artificial_names_preserved_with_sample_row_identity','exact_rate_option_names_verified','both_prior_failed_raw_models_replayed_byte_identical','unqualified_Windows_source_execution_SKIPPED3']:require(q.get(field)is True,'Missing original-identity/option/prerequisite proof: '+field)
 for field in ['expected_counts_preserved_without_rounding_and_negative_counts_refused','whole_integer_input_workflow_compatibility_proven']:require(q.get(field)is True,'Missing original input-contract proof: '+field)
 for field in ['current_packaged_build_passed','whole_default_direct_original_result_byte_identical','whole_cluster_automatic_and_explicit_controls_passed','whole_original_multisample_split_controls_passed','whole_original_upstream_test_inputs_passed','all_original81_definitions_match_before_and_after','all_successful_saved_native_Windows_Linux_checks_passed','literal_paper_cutoff_equality_preserved','missing_and_unqualified_prerequisites_SKIPPED3','invalid_nonfinite_and_whole_capacity_FAIL2','tampered_bundle_wrong_producer_and_missing_raw_result_FAIL2','all_original_inputs_and_source_unchanged','all_actual_scientific_JARs_and_driver_classes_retained','previous_failed_attempts_retained','no_upstream_source_patches','no_external_input_subsets','no_wrapper_identifier_or_nonfinite_repairs','no_silent_parameter_changes','no_old_identity_refresh','development_literature_pages_not_published']:require(q.get(field)is True,'Missing actual qualification proof: '+field)
 for field in ['independent_classifier_or_threshold_optimizer_reconstruction','independent_raw_RDS_decode','biological_error_rates_established','whole_paper_reproduced','whole_goal_complete']:require(q.get(field)is False,'Unsupported completion claim: '+field)
def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 audit=read(root/SOURCE_REVIEW);require(audit['status']=='PASS250_PRIMARY_XML_THREE_SCDBLFINDER_ROLES'and len(audit['sources'])==250 and len(audit['contexts'])==3 and audit['new_family_credit']==audit['new_review_credit']==0,'Original source-only review differs')
 roles={x['paper_id']:x for x in audit['roles']};reviews={x['pmcid']:x for x in audit['prepared_reviews']};require(set(roles)=={'P046','P049','P228'},'Whole source-role population differs')
 require({(x['paper_id'],x['paragraph_index'])for x in audit['contexts']}=={('P046',47),('P049',34),('P228',11)},'Whole named primary contexts differ')
 require(not [x for x in ledger['reviews']if x['tool_id']=='scdblfinder']and audit['prior_reviews_unchanged']==[],'Unexpected prior scDblFinder review requires reconciliation')
 for pid in ['P046','P049','P228']:
  paper=next(x for x in papers if x['paper_id']==pid);review=reviews[paper['pmcid']];use=next(x for x in paper['tools']if x['tool_id']=='scdblfinder')
  require(review['tool_id']=='scdblfinder'and review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']and review['use_summary']==roles[pid]['use_summary']and review['implementation_scope_note']==roles[pid]['implementation_scope_note']and review['supporting_evidence']==[],'Primary DOI/anchor/role differs')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=[],review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census');ledger['reviews'].append(copy.deepcopy(review))
 tool=next(x for x in inventory if x['id']=='scdblfinder');require(tool['implementation_status']=='missing'and tool['papers']==['P046','P049','P228'],'Original missing-tool membership differs')
 tool.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/ScDblFinderToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/ScDblFinderToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,paper_role_qualification=roles,source_review_status='three-primary-roles; scoped-original1234-qualified; whole-paper-review-open')
 definition=next(x for x in registry if x['id']=='scdblfinder');definition.update(current_coverage='upstream-adapter-validated',existing_source=tool['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(reviewed_tool_uses=2063,pending_tool_use_reviews=681,current_effective_registry=FOLDER+'/REGISTRY.json',scdblfinder_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole catalog transition arithmetic differs')
 after=dict(before)
 for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(v)
 prefix=('# Current scDblFinder workflow and source roles\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../scdblfinder-tools.md) and [qualification](../scdblfinder-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="scdblfinder-workflow-notice"><h2>Current scDblFinder workflow and source roles</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="scdblfinder-workflow-notice"'not in page and'<body>'in page,'Repeated or unrecognised development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole predecessor embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='scdblfinder',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=3,expanded_existing_reviews=0,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage
def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_SCDBLFINDER_DOUBLETS_WORKFLOW',qualification=Q,guide='docs/scdblfinder-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=3,expanded_existing_reviews=0,raw_primary_text_published=False,literature_pages_published=False,whole_goal_complete=False)
def check(root):
 tests=read(root/CATALOG_TESTS);require(tests['status']=='PASS_SEVEN_SCDBLFINDER_CATALOG_TESTS'and tests['tests']==7 and tests['failures']==tests['errors']==0,'Seven preservation/refusal tests required')
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact baseline differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide differs')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole metadata population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata differs');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not the exact qualified transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Whole provider/coverage/proof differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in [COMPAT,COVERAGE,PROOF]},'Whole checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated retained checksum differs');verify_sums(root,sums);return totals()
def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission and private receipt required');require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Whole original source replay differs');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==971,'Whole predecessor checksum population differs');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for n,v in before.items():z.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all_prior_review_bytes_archived=True,all_prior_reviews_unchanged=True)))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent catalog mutation');stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 for n,v in [(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(v))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_SCDBLFINDER_FAMILY_THREE_NEW_REVIEWS',totals=value,checksums=len(sums),whole_goal_complete=False)));return value
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply requires private evidence, NEW receipt and complete XML cache');v=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:v=check(a.root.resolve())
  print(json.dumps(v,indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete catalog admission; preserve original evidence and diagnose in a NEW attempt: '+str(e))
