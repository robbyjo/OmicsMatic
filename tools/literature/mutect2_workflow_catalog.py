"""One scoped original Mutect2 family, two new reviews and one preserved expanded role."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import scdblfinder_workflow_catalog as prior
import mutect2_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/mutect2-workflow-admission';VALIDATION='docs/literature/mutect2-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI=prior.CLI;OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt';SOURCE_REVIEW='docs/literature/mutect2-source-audit/SOURCE-REVIEW.json';CATALOG_TESTS=VALIDATION+'/CATALOG-TESTS.json'
COMPAT=DATA+'/mutect2-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/mutect2-workflow-coverage.json';PROOF=DATA+'/mutect2-workflow-validation.json'
ASSETS=['PROFILE.json','bind_runtime.py','LICENSE-APACHE-2.0.txt','request-example.json']
FIXTURES=['reference.fasta','reference.fasta.fai','unfiltered.vcf','filtered.vcf','SOURCE.json']
CODE=['tools/literature/mutect2_workflow_catalog.py','tools/literature/test_mutect2_workflow_catalog.py','tools/literature/mutect2_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py','docs/mutect2-tools.md',CLI,OLD_CLI,Q,CATALOG_TESTS,SOURCE_REVIEW]
CODE+=['src/main/java/org/jlinalg/cli/Mutect2'+n+'.java'for n in['Inputs','Request','Runtime','ToolsCli']]
CODE+=['src/main/java/org/jlinalg/sequence/'+n+'.java'for n in['SomaticPaperCriteria','Mutect2Variants','IndexedVariantPopulation']]
CODE+=['src/test/java/org/jlinalg/sequence/'+n+'Test.java'for n in['SomaticPaperCriteria','Mutect2Variants','IndexedVariantPopulation']]+['src/test/java/org/jlinalg/cli/Mutect2WorkflowTest.java']
CODE+=['src/main/resources/org/jlinalg/omics/mutect2/'+n for n in ASSETS]+['src/test/resources/org/jlinalg/sequence/mutect2-original-control/'+n for n in FIXTURES]
NOTE='Unchanged original GATK4.7.0.0 Mutect2/FilterMutectCalls provides guarded complete single-individual tumor/normal, tumor-only and single-sample mitochondrial workflows, optional original orientation learning, explicit whole BAM libraries, FASTA, targets and prior resources. Native Java scans all original BAM records and complete per-contig mapped-index populations; checks literal reference/VCF alleles and finite annotations; retains every variant, genotype and preexisting annotation through filtering; and independently replays complete per-contig VCF/index populations. Germline resources require per-alternate finite AF; PoN membership and POPAF are not population allele frequency. Original fitted AF is not replaced by AD ratios. Native supplied-evidence P042/P144 masks preserve inclusive/strict boundaries, missing/unassessable evidence and caller-intersection limits without removing rows. Missing/forbidden/unqualified prerequisites skip with SKIP3; invalid data, nonfinite critical output, numerical/convergence, integrity or capacity failures remain FAIL2. Actual BGZF BAM is required; no SAM/CRAM conversion or remote reference lookup occurs. Original models run upstream; no independent assembly/likelihood/filter refit, every-subinterval index proof, historical4.0/4.1.4.1 parity, circular mitochondrial reconstruction, CancerVision/Strelka/Platypus/in-house caller or whole-paper reproduction is claimed.'
ACTION='Read docs/mutect2-tools.md, exported SETUP.txt, root/bundle WARNINGS.md, FAILURE.json, failure.stacktrace, source-findings.json and every original process stdout/stderr/ledger. Reuse the pinned official GATK4.7 JAR and permitted working Java17+; where needed install separately only where allowed, otherwise ask the administrator for the exact offline prerequisite and skip analysis. Bind the complete existing runtime in a NEW report; analysis never installs software. Preserve every whole input, raw/partial/failed output, required runtime and actual producing JAR/driver class. Diagnose before NEW output; never patch upstream, subset external inputs to pass, rename IDs, repair nonfinite values, silently change science/capacity or refresh old identities. Inspect coverage/reference/targets/thresholds for zero calls and original evidence for missing AF. Cell Ranger remains excluded; MaxQuant remains skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2744 observations;2065 reviewed uses and679 pending. There are197 scoped families(37native,160upstream) and235 missing labels. This checkpoint adds two new primary-use reviews, expands one already reviewed role without rewriting it and adds one scoped upstream family. Native components receive no separate family credit. The full250-paper goal remains active.'
VALID_CASES={'whole-original-mito','paired-two-tumor-libraries-default','tumor-only-germline-pon-fdr','paired-targeted-orientation-contamination','tumor-only-explicit-fraction-filter','tumor-only-whole-bgzf-resources','paired-equivalent-interval-list','paired-explicit-no-call-boundary','tumor-only-explicit-all-filtered'}
REFUSAL_CASES={'missing-runtime','unknown-edition','missing-input','unqualified-cram','unqualified-sam','unsupported-sample-encoding','wrong-sample','bam-record-capacity','variant-record-capacity','corrupt-bam','bad-reference-index','invalid-resource-af'}
QUALIFIED_FLAGS=['current_packaged_build_passed','all_48_contract_tests_passed','all_whole_original_mito_records_equal_direct_upstream','all_authored_workflows_equal_separate_direct_original_records','all_BAM_libraries_and_original_records_retained','native_complete_BAM_reference_and_per_contig_index_checks_passed','native_complete_VCF_reference_AF_and_per_contig_index_checks_passed','whole_BGZF_resources_and_equivalent_interval_list_passed','original_orientation_model_and_contamination_inputs_passed','zero_call_and_all_filtered_findings_actionable','all_successful_saved_captures_verified_on_Windows_and_Linux','tampered_output_missing_raw_wrong_producer_and_input_identity_refused','unqualified_Windows_source_execution_SKIPPED3','unqualified_SAM_CRAM_skipped_before_reference_decoding','missing_unqualified_prerequisites_SKIPPED3','invalid_nonfinite_and_complete_capacity_FAIL2','all_actual_producing_JARs_and_driver_classes_retained','all_original_runtime_and_input_bytes_unchanged','previous_failed_attempts_retained','no_upstream_patches','no_external_input_subsets','no_silent_parameter_changes','no_identifier_or_nonfinite_repairs','no_old_identity_refresh','all_preceding2063_reviews_unchanged','development_literature_pages_not_published']
UNSUPPORTED_FLAGS=['independent_caller_or_filter_model_refit','every_possible_subinterval_index_proven','historical_author_editions_qualified','whole_paper_reproduced','whole_goal_complete']
def totals():
 d=prior.totals();d.update(reviewed_uses=2065,pending_uses=679,scoped_families=197,upstream=160,missing_labels=235);return d
def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("scdblfinder-tools"))\n            return ScDblFinderToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 add=b'        if (arguments.length > 0 && arguments[0].equals("mutect2-tools"))\n            return Mutect2ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help_anchor=b'              java -jar omicsmatic-<version>.jar scdblfinder-tools --help\n';help_add=b'              java -jar omicsmatic-<version>.jar mutect2-tools --help\n'
 require(before.count(anchor)==before.count(help_anchor)==1 and after==before.replace(anchor,anchor+add,1).replace(help_anchor,help_anchor+help_add,1),'Only literal Mutect2 dispatch/help insertions allowed')
def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   chunk=b''.join(new[a:b]);require(op=='insert'and i==j,'No scientific source waiver');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Literal dispatch inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='mutect2',scope='Only literal dispatch/help insertions; no scientific waiver or old identity refresh.',paths=[row])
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
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_COMPLETE_ORIGINAL_MUTECT2_WORKFLOWS'and q['editions']==['4.7.0.0'],'Original qualification missing')
 require(q['java_tests']==48 and q['primary_XMLs_checked']==250 and q['source_roles']==3 and q['new_primary_reviews']==2 and q['expanded_existing_roles']==1,'Complete native/source population differs')
 require(set(q['valid_original_workflows'])==VALID_CASES and set(q['expected_refusal_controls'])==REFUSAL_CASES,'Complete workflow/refusal population differs')
 for field in QUALIFIED_FLAGS:require(q.get(field)is True,'Missing actual qualification proof: '+field)
 for field in UNSUPPORTED_FLAGS:require(q.get(field)is False,'Unsupported completion claim: '+field)
def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 audit=read(root/SOURCE_REVIEW);require(audit['status']=='PASS250_PRIMARY_XML_THREE_DISTINCT_MUTECT2_ROLES'and len(audit['sources'])==250 and len(audit['contexts'])==3 and not audit['other_structures']and audit['new_family_credit']==audit['new_review_credit']==0,'Whole original source review differs')
 roles={x['paper_id']:x for x in audit['roles']};reviews={x['pmcid']:x for x in audit['prepared_reviews']};require(set(roles)=={'P042','P137','P144'}and len(reviews)==2,'Whole source-role population differs')
 require({(x['paper_id'],x['paragraph_index'])for x in audit['contexts']}=={('P042',41),('P137',47),('P144',25)},'Whole named primary contexts differ')
 old_reviews=copy.deepcopy(ledger['reviews']);previous=[x for x in old_reviews if x['tool_id']=='mutect2'];require(len(previous)==1 and previous==audit['prior_reviews_unchanged']and previous[0]['pmcid']==roles['P042']['pmcid'],'Previous reviewed role must remain unchanged')
 old_p042=copy.deepcopy(next(x for x in papers if x['paper_id']=='P042'))
 for pid in ['P137','P144']:
  paper=next(x for x in papers if x['paper_id']==pid);review=reviews[paper['pmcid']];use=next(x for x in paper['tools']if x['tool_id']=='mutect2')
  require(review['tool_id']=='mutect2'and review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']==roles[pid]['anchor']['paragraph_sha256']and review['use_summary']==roles[pid]['use_summary']and review['implementation_scope_note']==roles[pid]['implementation_scope_note']and review['supporting_evidence']==[],'Primary DOI/anchor/role differs')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=[],review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census');ledger['reviews'].append(copy.deepcopy(review))
 require(ledger['reviews'][:-2]==old_reviews and next(x for x in papers if x['paper_id']=='P042')==old_p042,'Existing reviewed evidence changed')
 tool=next(x for x in inventory if x['id']=='mutect2');require(tool['implementation_status']=='missing'and tool['papers']==['P042','P137','P144'],'Original missing-tool membership differs')
 tool.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/Mutect2ToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/Mutect2ToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,paper_role_qualification=roles,source_review_status='three-primary-roles; two-new-reviews; preceding-review-preserved; scoped-original4700-qualified; whole-paper-review-open',native_helper_source='src/main/java/org/jlinalg/sequence/SomaticPaperCriteria.java',native_contract_sources=['src/main/java/org/jlinalg/sequence/Mutect2Variants.java','src/main/java/org/jlinalg/sequence/IndexedVariantPopulation.java'])
 definition=next(x for x in registry if x['id']=='mutect2');definition.update(current_coverage='upstream-adapter-validated',existing_source=tool['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(reviewed_tool_uses=2065,pending_tool_use_reviews=679,current_effective_registry=FOLDER+'/REGISTRY.json',mutect2_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole transition arithmetic differs')
 after=dict(before)
 for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(v)
 prefix=('# Current Mutect2 workflow and source roles\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../mutect2-tools.md) and [qualification](../mutect2-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="mutect2-workflow-notice"><h2>Current Mutect2 workflow and source roles</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="mutect2-workflow-notice"'not in page and'<body>'in page,'Repeated or unrecognised development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole predecessor embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='mutect2',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=2,expanded_existing_roles=1,all_preceding_reviews_unchanged=True,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage
def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_MUTECT2_CALL_AND_FILTER_WORKFLOWS',qualification=Q,guide='docs/mutect2-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=2,expanded_existing_roles=1,all_preceding_reviews_unchanged=True,raw_primary_text_published=False,literature_pages_published=False,whole_goal_complete=False)
def check(root):
 tests=read(root/CATALOG_TESTS);require(tests['status']=='PASS_SEVEN_MUTECT2_CATALOG_TESTS'and tests['tests']==7 and tests['failures']==tests['errors']==0,'Seven preservation/refusal tests required')
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact baseline differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide differs')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole metadata population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata differs');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not exact qualified transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Whole registry/coverage/proof differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in[COMPAT,COVERAGE,PROOF]},'Whole checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated checksum differs');verify_sums(root,sums);return totals()
def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission and private receipt required');require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Whole original source replay differs');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==974,'Whole predecessor checksum population differs');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for n,v in before.items():z.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all_prior_bytes_archived=True,all_prior2063_reviews_unchanged=True)))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent metadata mutation');stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 for n,v in[(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(v))
 for n in[n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_MUTECT2_FAMILY_TWO_NEW_REVIEWS_ONE_EXPANDED_ROLE',totals=value,checksums=len(sums),whole_goal_complete=False)));return value
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply requires private evidence, NEW receipt and complete XML cache');v=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:v=check(a.root.resolve())
  print(json.dumps(v,indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete catalog admission; preserve original evidence and diagnose in a NEW attempt: '+str(e))
