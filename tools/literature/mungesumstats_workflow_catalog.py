"""One original MungeSumstats family, one new primary review and one expansion."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import slingshot_workflow_catalog as prior
import mungesumstats_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/mungesumstats-workflow-admission';VALIDATION='docs/literature/mungesumstats-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI=prior.CLI;OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt';SOURCE_REVIEW='docs/literature/mungesumstats-source-audit/SOURCE-REVIEW.json'
COMPAT=DATA+'/mungesumstats-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/mungesumstats-workflow-coverage.json';PROOF=DATA+'/mungesumstats-workflow-validation.json';CATALOG_TESTS=VALIDATION+'/CATALOG-TESTS.json'
ASSETS=['LOCK.json','SOURCE.json','CHAIN-SOURCE.json','bind_runtime.py','probe.R','original_guard.R','native_export.R','workflow.R','prepare_runtime.py','references_prepare.R','SETUP.md','request-example.json','MungeSumstats_1.10.1.tar.gz','dependencies-explicit.txt','LICENSE-Artistic-2.0.txt','references.json']
FIXTURES=['sample-'+p+'-'+m+'.f64'for p in ['basic','ties','zero','random']for m in ['sum','giant','metal','ldsc']]+['z-from-p.f64','z-from-beta.f64','allele-swap-input.f64','allele-swap-output.f64','PROVENANCE.json','integer-tied-groups.f64','INTEGER-TIE-PROVENANCE.json']
CODE=['tools/literature/mungesumstats_workflow_catalog.py','tools/literature/test_mungesumstats_workflow_catalog.py','tools/literature/mungesumstats_source_audit.py','tools/literature/test_mungesumstats_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py','tools/literature/mungesumstats110/OriginalNumerics.R','docs/mungesumstats-tools.md',CLI,OLD_CLI,Q,CATALOG_TESTS,SOURCE_REVIEW]+['src/main/java/org/jlinalg/cli/MungeSumstats'+n+'.java'for n in ['Audit','Request','Runtime','ToolsCli']]+['src/main/java/org/jlinalg/genetics/MungeSumstatsMath.java','src/test/java/org/jlinalg/genetics/MungeSumstatsMathTest.java','src/test/java/org/jlinalg/genetics/MungeSumstatsOriginalMathTest.java','src/test/java/org/jlinalg/cli/MungeSumstatsWorkflowTest.java']+['src/main/resources/org/jlinalg/omics/mungesumstats/'+n for n in ASSETS]+['src/test/resources/org/jlinalg/genetics/mungesumstats/'+n for n in FIXTURES]
CODE+=['src/main/java/org/jlinalg/genetics/MungeSumstatsMean.java','tools/literature/mungesumstats110/OriginalIntegerTies.R','tools/literature/mungesumstats110/IntegerTieProbe.java',VALIDATION+'/R-MEAN-FINDING.json',VALIDATION+'/WORKFLOW-REUSE-PROOF.json',VALIDATION+'/PARSER-FAILURE-FINDING.json']
NOTE='Unchanged MungeSumstats1.10.1 performs complete requested summary-statistic formatting/QC with explicit GRCh37/GRCh38 and dbSNP144/155 references. Original column/ID inference, allele changes, imputation and filters remain source operations with whole original inputs, outputs, indicators and exclusion logs retained. Known premature original-parser reads remain FAIL2 even when a returned table is finite; the original IEU partial capture is retained unreportable. Native Java checks all exported finite critical statistics, requested forced signed-Z relationships and original numerical sample-size/allele-swap controls. Conversion uses complete original bundled Ensembl chains dated2022-11-25 through the unchanged existing-cache branch. Numerical, integrity and whole-capacity failures remain FAIL2; missing/forbidden/unqualified prerequisites skip dependent analysis with SKIP3. Paper versions, reference releases and exact arguments are unreported. Independent full QC/reference-allele reconstruction, raw-RDS decode, downstream TWAS/FUMA, METAL/LDSC, instrument selection/MR and whole-paper reproduction are not established.'
ACTION='Read docs/mungesumstats-tools.md, exported SETUP.md, WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/PARSER-FAILURE.json, diagnostics.json, original QC/exclusion logs and process stderr. Install complete exact references/runtime only where permitted; otherwise ask the administrator and skip dependent analysis. Invalid data, nonfinite critical output, capacity, numerical or integrity failure admits no complete result. Retain all whole inputs, original/partial models, producing JARs/driver classes and failed attempts. Diagnose before NEW output; no source patches, external input subsets, identifier/nonfinite repairs, silent setting changes or saved-identity refreshes. Inspect original requested QC transformations and zero-P/infinite-Z failures. Cell Ranger remains excluded; MaxQuant remains skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2744 observations;2060 reviewed uses and684 pending. There are195 scoped families(37native,158upstream) and237 missing labels. This checkpoint adds one primary-use review and one scoped upstream family; P019 gains its additional formatting/identifier context without a second review credit. Existing P120 review remains unchanged. No separate native-family credit is assigned. The full250-paper objective remains active.'
def totals():
 d=prior.totals();d.update(reviewed_uses=2060,pending_uses=684,scoped_families=195,upstream=158,missing_labels=237);return d
def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("slingshot-tools"))\n            return SlingshotToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("mungesumstats-tools"))\n            return MungeSumstatsToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help_anchor=b'              java -jar omicsmatic-<version>.jar slingshot-tools --help\n';help_added=b'              java -jar omicsmatic-<version>.jar mungesumstats-tools --help\n'
 require(before.count(anchor)==before.count(help_anchor)==1 and after==before.replace(anchor,anchor+added,1).replace(help_anchor,help_anchor+help_added,1),'Only literal MungeSumstats dispatch/help insertions are allowed')
def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   chunk=b''.join(new[a:b]);require(op=='insert'and i==j,'No scientific source waiver');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Literal dispatch inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='mungesumstats',scope='Only literal dispatch/help insertions; no scientific waiver or old identity refresh.',paths=[row])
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
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_COMPLETE_ORIGINAL_MUNGESUMSTATS_WORKFLOW'and q['editions']==['1.10.1'],'Original qualification missing')
 require(q['java_tests']==18 and q['source_review_tests']==5 and q['original_numerical_comparisons']==19635,'Whole numerical/source test population differs')
 require(q.get('all3159_integer_tie_regressions_passed')is True and q.get('original80_discrepancies_and_old_producer_retained')is True,'Original tied-mean discrepancy/correction proof missing')
 for field in ['current_packaged_build_passed','whole_original_valid_example_controls_passed','both_genome_builds_and_dbSNP144_155_qualified','whole_original_bundled_chain_conversion_passed','all_original129_functions_match','all_successful_saved_native_Windows_Linux_checks_passed','missing_and_unqualified_prerequisites_SKIPPED3','invalid_nonfinite_and_whole_capacity_FAIL2','known_premature_original_parser_reads_FAIL2','earlier_finite_IEU_capture_retained_unreportable','tampered_bundle_and_wrong_producer_FAIL2','all_original_inputs_and_source_unchanged','all_actual_scientific_JARs_and_driver_classes_retained','previous_failed_attempts_retained','no_upstream_source_patches','no_external_input_subsets','no_wrapper_identifier_or_nonfinite_repairs','no_silent_parameter_changes','no_old_identity_refresh','development_literature_pages_not_published']:require(q.get(field)is True,'Missing actual qualification proof: '+field)
 for field in ['independent_full_QC_or_reference_allele_reconstruction','independent_raw_RDS_decode','whole_paper_reproduced','whole_goal_complete']:require(q.get(field)is False,'Unsupported completion claim: '+field)
def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 audit=read(root/SOURCE_REVIEW);require(audit['status']=='PASS250_PRIMARY_XML_FOUR_NAMED_CONTEXTS_THREE_DISTINCT_ROLES'and len(audit['sources'])==250 and len(audit['contexts'])==4 and audit['new_family_credit']==audit['new_review_credit']==0,'Original source-only review differs')
 roles={x['paper_id']:x for x in audit['roles']};reviews={x['pmcid']:x for x in audit['prepared_reviews']};require(set(roles)=={'P019','P120','P189'},'Whole source role population differs')
 require({(x['paper_id'],x['paragraph_index'])for x in audit['contexts']}=={('P019',45),('P019',47),('P120',24),('P189',9)},'Whole named source contexts differ')
 prior_reviews=[x for x in ledger['reviews']if x['tool_id']=='mungesumstats'];require(prior_reviews==audit['prior_reviews_unchanged'],'Historical primary reviews differ')
 for pid in ['P019','P189']:
  paper=next(x for x in papers if x['paper_id']==pid);review=reviews[paper['pmcid']];use=next(x for x in paper['tools']if x['tool_id']=='mungesumstats')
  require(review['tool_id']=='mungesumstats'and review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']and review['use_summary']==roles[pid]['use_summary']and review['implementation_scope_note']==roles[pid]['implementation_scope_note'],'Primary DOI/anchor/role differs')
  expected_support=[{k:x[k]for k in ['paragraph_index','section','paragraph_sha256']}for x in audit['contexts']if x['paper_id']==pid and x['paragraph_index']!=use['evidence_paragraph_index']];require(review['supporting_evidence']==expected_support,'Complete supporting source anchors differ')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census')
  previous=[i for i,x in enumerate(ledger['reviews'])if x['tool_id']=='mungesumstats'and x['pmcid']==paper['pmcid']]
  if pid=='P019':require(len(previous)==1 and len(review['supporting_evidence'])==1 and review['supporting_evidence'][0]['paragraph_index']==45,'P019 expansion differs');ledger['reviews'][previous[0]]=copy.deepcopy(review)
  else:require(not previous,'P189 already reviewed');ledger['reviews'].append(copy.deepcopy(review))
 tool=next(x for x in inventory if x['id']=='mungesumstats');require(tool['implementation_status']=='missing'and tool['papers']==['P019','P120','P189'],'Original missing membership differs')
 tool.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/MungeSumstatsToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/MungeSumstatsToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,paper_role_qualification=roles,source_review_status='three-primary-roles; P019-expanded; P189-new; scoped-original110-qualified; whole-paper-review-open')
 definition=next(x for x in registry if x['id']=='mungesumstats');definition.update(current_coverage='upstream-adapter-validated',existing_source=tool['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(reviewed_tool_uses=2060,pending_tool_use_reviews=684,current_effective_registry=FOLDER+'/REGISTRY.json',mungesumstats_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole catalog transition arithmetic differs')
 after=dict(before)
 for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(v)
 prefix=('# Current MungeSumstats workflow and expanded source roles\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../mungesumstats-tools.md) and [qualification](../mungesumstats-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="mungesumstats-workflow-notice"><h2>Current MungeSumstats workflow and source roles</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="mungesumstats-workflow-notice"'not in page and'<body>'in page,'Repeated/unrecognised development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole predecessor embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='mungesumstats',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=1,expanded_existing_reviews=1,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage
def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_MUNGESUMSTATS_FORMAT_WORKFLOW',qualification=Q,guide='docs/mungesumstats-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=1,expanded_existing_reviews=1,raw_primary_text_published=False,literature_pages_published=False,whole_goal_complete=False)
def check(root):
 tests=read(root/CATALOG_TESTS);require(tests['status']=='PASS_SEVEN_MUNGESUMSTATS_CATALOG_TESTS'and tests['tests']==7 and tests['failures']==tests['errors']==0,'Seven preservation/refusal tests required')
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact baseline differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide differs')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole metadata population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata differs');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not exact qualified transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Whole provider/coverage/proof differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in [COMPAT,COVERAGE,PROOF]},'Whole checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated retained checksum differs');verify_sums(root,sums);return totals()
def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission/private receipt required');require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Whole original source replay differs');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==968,'Whole predecessor checksum population differs');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for n,v in before.items():z.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all_prior_review_bytes_archived=True,one_existing_review_explicitly_expanded=True)))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent catalog mutation');stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 for n,v in [(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(v))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_MUNGESUMSTATS_FAMILY_ONE_NEW_REVIEW_ONE_EXPANSION',totals=value,checksums=len(sums),whole_goal_complete=False)));return value
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply requires retained private evidence, NEW receipt and complete XML cache');v=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:v=check(a.root.resolve())
  print(json.dumps(v,indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete catalog admission; preserve original evidence and diagnose in a NEW attempt: '+str(e))
