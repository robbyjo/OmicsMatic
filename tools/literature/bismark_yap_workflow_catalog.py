"""Admit two scoped mapping families and three source reviews; preserve the entire predecessor."""
import argparse,base64,copy,difflib,gzip,html,io,json,os,re,zipfile
from pathlib import Path
import strelka2_workflow_catalog as prior
import bismark_yap_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/bismark-yap-workflow-admission';VALIDATION='docs/literature/bismark-yap-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI=prior.CLI;BEFORE='docs/literature/bismark-yap-dispatch-validation';OLD_CLI=BEFORE+'/JLinAlgCli-before.java.txt'
SOURCE_REVIEW='docs/literature/bismark-yap-source-audit/SOURCE-REVIEW.json';CATALOG_TESTS=VALIDATION+'/CATALOG-TESTS.json'
COMPAT=DATA+'/bismark-yap-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/bismark-yap-workflow-coverage.json';PROOF=DATA+'/bismark-yap-workflow-validation.json'
YAP_QUAL='docs/literature/bismark-paused-checkpoint/YAP-MAPPING-QUALIFICATION-20261130.json'
MAPPING_QUAL='docs/literature/bismark-paused-checkpoint/MAPPING-QUALIFICATION-20261130.json'
NOTES={'bismark':source.NOTE_BISMARK,'cemba-data':source.NOTE_YAP}
SOURCES={'bismark':'src/main/java/org/jlinalg/cli/BismarkToolsCli.java','cemba-data':'src/main/java/org/jlinalg/cli/Yap168ToolsCli.java'}
MEMBERS={'bismark':['P046','P053','P061'],'cemba-data':['P053','P061']}
ACTION='Read the main guide, root WARNINGS.md, FAILURE.json and each original process log. Download/install only in separate permitted setup; if forbidden or exact prerequisites are unavailable, report SKIP3/exit3, skip dependent analysis and supply exact offline prerequisites or ask the administrator. Keep local WSL disabled. FAIL2/exit2 means invalid data, integrity, process, numerical or whole-cohort capacity failure; no completed prefix. Preserve original inputs and diagnose in a NEW output path. Never patch source, repair names/nonfinite values, drop external inputs, refresh old identities or silently change scientific parameters. Supply demultiplexed YAP cells and explicit reference/provenance, engine basis and capacities; paper patch versions and biological QC remain separate. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.'
NOTICE='250 frozen papers; 453 labels; 492 providers; 2744 observations; 2070 reviewed uses and 674 pending. There are 200 scoped families (37 native, 163 upstream) and 232 missing labels. Two scoped upstream mapping families and three source reviews are added. Both existing P061 reviews and the entire P061 observation population remain unchanged. Native helper components receive no extra family credit. Whole-paper and whole-goal completion remain open.'
EDITS={
 CLI:[('        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))','        if (arguments.length > 0 && arguments[0].equals("bismark-tools"))\n            return BismarkToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n        if (arguments.length > 0 && arguments[0].equals("yap168-tools"))\n            return Yap168ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n        if (arguments.length > 0 && arguments[0].equals("genomic-signal"))'),('              java -jar omicsmatic-<version>.jar strelka2-tools --help\n','              java -jar omicsmatic-<version>.jar strelka2-tools --help\n              java -jar omicsmatic-<version>.jar bismark-tools --help\n              java -jar omicsmatic-<version>.jar yap168-tools --help\n')],
 SOURCES['bismark']:[('Original mapping/deduplication and the deposited YAP two-pass workflow remain separate pending qualifications.','Original mapping/deduplication and YAP workflows have separate scoped qualifications; consult their current guides.')],
 'tools/literature/bismark_mapping_controls.py':[('    args = parser.parse_args()','    parser.add_argument("--main-dispatch", action="store_true", help="Exercise the real public project command instead of the standalone class")\n    args = parser.parse_args()'),('            run(label, [java, "-cp", jar, "org.jlinalg.cli.BismarkToolsCli", "--request", request_file,','            entry = ["-jar", jar, "bismark-tools"] if args.main_dispatch else ["-cp", jar, "org.jlinalg.cli.BismarkToolsCli"]\n            run(label, [java] + entry + ["--request", request_file,')],
 'tools/literature/yap168_pipeline_controls.py':[('    args = parser.parse_args()','    parser.add_argument("--main-dispatch", action="store_true", help="Exercise the real public project command instead of the standalone class")\n    args = parser.parse_args()'),('        commands.run([programs["java"], "-Xmx1024m", "-XX:ActiveProcessorCount=2", "-cp", args.jar.absolute(), "org.jlinalg.cli.Yap168ToolsCli", "--request", path, "--out", out], root, expected=expected)','        entry = ["-jar", args.jar.absolute(), "yap168-tools"] if args.main_dispatch else ["-cp", args.jar.absolute(), "org.jlinalg.cli.Yap168ToolsCli"]\n        commands.run([programs["java"], "-Xmx1024m", "-XX:ActiveProcessorCount=2"] + entry + ["--request", path, "--out", out], root, expected=expected)')]}
SAVED={CLI:'JLinAlgCli-before.java.txt',SOURCES['bismark']:'BismarkToolsCli-before.java.txt','tools/literature/bismark_mapping_controls.py':'bismark_mapping_controls-before.py.txt','tools/literature/yap168_pipeline_controls.py':'yap168_pipeline_controls-before.py.txt'}
ATTR='.gitattributes'
ATTRIBUTE_RULES='\n# Preserve exact Bismark/YAP source reviews and catalog compatibility inputs.\ndocs/literature/bismark-yap-source-audit/** -text whitespace=cr-at-eol\ndocs/literature/bismark-yap-dispatch-validation/** -text whitespace=cr-at-eol\ndocs/literature/bismark-yap-workflow-validation/** -text whitespace=cr-at-eol\ndocs/literature/bismark-yap-workflow-admission/** -text whitespace=cr-at-eol\n'
EDITS[ATTR]=[];SAVED[ATTR]='gitattributes-before.txt'
CODE=['tools/literature/bismark_yap_workflow_catalog.py','tools/literature/test_bismark_yap_workflow_catalog.py','tools/literature/bismark_yap_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py','tools/literature/catalog_count_invariants.py','docs/bismark-yap-tools.md',Q,CATALOG_TESTS,SOURCE_REVIEW,YAP_QUAL,MAPPING_QUAL,BEFORE+'/CHECKPOINT.json','.github/workflows/bismark-yap-dispatch-validation.yml']+list(EDITS)+[BEFORE+'/'+n for n in SAVED.values()]
CODE+=['src/main/java/org/jlinalg/cli/'+n+'.java'for n in['BismarkBams','BismarkFastqs','BismarkMappingRequest','BismarkRuntime','BismarkMappingWorkflow','Yap168Workflow','Yap168ToolsCli','Yap168Runtime','Yap168Request','Yap168Outputs','Yap168ReadSplitCli','NextflowProcess']]
CODE+=['src/main/java/org/jlinalg/sequence/'+n+'.java'for n in['BismarkCytosines','BismarkPaperCriteria','Yap168ReadSplitter','FastaIndexes']]
CODE+=['src/test/java/org/jlinalg/cli/BismarkYapDispatchTest.java']
CODE+=sorted(p.relative_to(ROOT).as_posix()for folder in ['bismark','yap168','yap168-runtime']for p in(ROOT/'src/main/resources/org/jlinalg/omics'/folder).rglob('*')if p.is_file())
CODE+=list(read(ROOT/MAPPING_QUAL)['committed_source_identities'])+list(read(ROOT/YAP_QUAL)['source_pins'])
CODE+=sorted(p.relative_to(ROOT).as_posix()for folder in ['src/test/java/org/jlinalg/cli','src/test/java/org/jlinalg/sequence']for p in(ROOT/folder).glob('Yap168*Test.java'))
CODE=sorted(set(CODE))

def totals():
 d=prior.totals();d.update(reviewed_uses=2070,pending_uses=674,scoped_families=200,upstream=163,missing_labels=232);return d

def source_bytes(name,before,after):
 if name==ATTR:
  require(ATTRIBUTE_RULES.encode()not in before and after==before+ATTRIBUTE_RULES.encode(),'Only literal byte-preservation attribute rules may be appended');return
 expected=before
 for old,new in EDITS[name]:
  old,new=old.encode(),new.encode();require(expected.count(old)==1,'Nonunique literal interface edit');expected=expected.replace(old,new,1)
 require(after==expected,'Only declared dispatch/help/control-entry edits allowed: '+name)

def preceding_mapping_cli(root):
 name=SOURCES['bismark'];before=(root/BEFORE/SAVED[name]).read_bytes();old=b'    private static void exportSetup(Path root)throws IOException {';new=b'    static void exportSetup(Path root)throws IOException {'
 require(before.count(new)==1 and old not in before,'Only the qualified YAP setup-export visibility change is permitted')
 restored=before.replace(new,old,1);expected=read(root/MAPPING_QUAL)['committed_source_identities'][name]
 require(identity(restored)==expected,'Exact original Bismark mapping CLI cannot be reconstructed');return restored

def compatibility(root):
 rows=[];checkpoint=read(root/BEFORE/'CHECKPOINT.json')['source_compatibility']
 for name in EDITS:
  before=(root/BEFORE/SAVED[name]).read_bytes();after=(root/name).read_bytes();source_bytes(name,before,after)
  if name!=ATTR:require(identity(before)==checkpoint[name]['before']and identity(after)==checkpoint[name]['after'],'Published interface source identities differ')
  old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
  for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
   if op=='equal':continue
   raw=b''.join(old[i:j]);stream=io.BytesIO()
   with gzip.GzipFile(fileobj=stream,mode='wb',mtime=0,filename='')as zipped:zipped.write(raw)
   edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(b''.join(new[a:b])),before_bytes=len(raw),before_chunk_sha256=digest(raw),before_gzip_base64=base64.b64encode(stream.getvalue()).decode()))
  row=dict(path=name,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(reverse_delta(after,row)==before,'Exact interface inverse differs');rows.append(row)
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['bismark','cemba-data'],scope='Generic reconstruction permits only literal JLinAlgCli and byte-preservation attribute edits. Separately verified Bismark warning and control-entry changes do not waive scientific-source identities or refresh old qualifications.',paths=[r for r in rows if r['path']in[CLI,ATTR]],separate_interface_paths=[r for r in rows if r['path']not in[CLI,ATTR]])

class PriorRoot:
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(BEFORE+'/'+SAVED[str(name)]if str(name)in[CLI,ATTR]else name)
 def resolve(self):return self.root.resolve()

def predecessor(root,before):
 compatibility(root);require(prior.check(PriorRoot(root))==prior.totals(),'Whole 198-family predecessor differs');require(before=={n:(root/n).read_bytes()for n in META},'Concurrent metadata mutation');return read(root/prior.FOLDER/'REGISTRY.json')

def archived_predecessor(root,before):
 view=PriorRoot(root);compatibility(root);prior.compatibility(view);folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Archived predecessor differs');require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior source identities differ')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole predecessor archive population differs');older={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Prior original metadata differs');registry=prior.archived_predecessor(view,older);expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q));require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact 198-family predecessor transition differs');return registry

def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_BISMARK_YAP_AND_PUBLIC_DISPATCH','Actual original/public-dispatch qualification missing')
 require(q['primary_XMLs_checked']==250 and q['source_roles']==5 and q['new_primary_reviews']==3 and q['preserved_prior_reviews']==2,'Whole source-review qualification differs')
 require(q['windows_tests']==q['linux_tests']==dict(tests=130,failures=0,errors=0,skipped=1),'Full focused platform tests required')
 run=q['public_dispatch_run'];require(run['status']=='completed'and run['conclusion']=='success'and len(run['head_sha'])==40 and len(run['jobs'])==3 and all(x['conclusion']=='success'for x in run['jobs']),'Actual public-dispatch jobs incomplete')
 require(set(q['public_dispatch_contexts'])=={'WGBS_BISMARK0162_BOWTIE2241','YAP_TWO_PASS_BISMARK0201_BOWTIE131'},'Whole public-dispatch context population differs')
 controls=q['public_dispatch_controls'];require(set(controls)=={'wgbs','yap_two_pass'},'Both actual original/packaged comparison records required')
 wgbs=controls['wgbs'];require(wgbs['status']=='PACKAGED_BISMARK_ORIGINAL_MAPPING_COMPARISONS_PASS'and wgbs['bismark']=='0.16.2'and wgbs['aligner']=='bowtie2-2.4.1'and wgbs['whole_original_read_pairs']==10000 and wgbs['contexts']==['ALL_CX','CG_ONLY'],'Whole original public WGBS population differs')
 for key in ['complete_bam_populations_compared','every_original_report_row_compared','per_sample_deduplication_before_replicate_merging','deliberate_whole_input_reuse_is_software_control_only']:require(wgbs[key]is True,'Missing complete WGBS comparison: '+key)
 require(wgbs['negative_controls']==dict(missing_runtime=3,invalid_final_sample=2,late_report_capacity=2,runtime_integrity=2)and wgbs['YAP_qualified']is False and wgbs['biological_data_or_whole_paper_reproduced']is False,'WGBS refusals or scope differs')
 yap=controls['yap_two_pass'];require(yap['status']=='WHOLE_ORIGINAL_AND_PACKAGED_YAP_COHORTS_MATCH'and yap['mode']=='SNM3C_TWO_PASS'and yap['engine_basis']=='DEPOSITED_TEMPLATE'and yap['bismark']=='0.20.1'and yap['aligner']=='bowtie-1.3.1'and yap['whole_cells']==len(yap['comparisons'])==2,'Whole YAP source context differs')
 require(yap['negative_cohorts']==['late_allc_capacity_FAIL2','original_confirmed_late_invalid_fastq_FAIL2','missing_runtime_SKIP3']and yap['biological_replication']is False and yap['catalog_credit']==0,'YAP negative/scope population differs')
 require(q['actual_linux_jar']==wgbs['producing_jar']==yap['jar']and q['public_dispatch_invocations']==dict(wgbs=6,yap_two_pass=4),'Actual producing JAR/public invocation population differs')
 require(q['preceding_mapping_profiles']==5 and q['preceding_yap_contexts']==6 and q['all_original_whole_populations_equal']is True and q['all_negative_cohorts_refused']is True,'Complete original source qualification missing')
 for key in ['demultiplexing_qualified','automatic_biological_QC_imposed','whole_paper_reproduced','whole_goal_complete','independent_methylation_model_refit','native_helper_extra_family_credit']:
  require(q[key]is False,'Unsupported scientific or completion claim: '+key)

def qualified_sources(root,q):
 require({n:pin(root/n)for n in[YAP_QUAL,MAPPING_QUAL]}==q['preceding_qualifications'],'Prior qualification identities differ')
 for name,expected in q['source_pins'].items():require(pin(root/name)==expected,'Actual qualified runtime source differs: '+name)
 yap=read(root/YAP_QUAL);mapping=read(root/MAPPING_QUAL)
 require(yap['status']=='SCOPED_DECLARED_CELL_YAP168_ONE_TWO_PASS_MAPPING_QUALIFIED'and yap['workflow_run']['conclusion']=='success'and len(yap['whole_original_contexts'])==6 and yap['validation_totals']['negative_native_cohorts_refused']==18,'Prior complete YAP qualification differs')
 require(mapping['status']=='SCOPED_ORIGINAL_WGBS_AND_SINGLE_END_MAPPING_ADAPTER_QUALIFIED'and mapping['workflow_run']['conclusion']=='success'and len(mapping['profiles'])==5,'Prior complete Bismark qualification differs')
 for name,expected in yap['source_pins'].items():
  actual=pin(root/BEFORE/SAVED[name])if name in SAVED else pin(root/name)
  require(actual==expected,'Prior YAP source is not identical apart from literal interface edits: '+name)
 for name,expected in mapping['committed_source_identities'].items():
  if name==SOURCES['bismark']:actual=identity(preceding_mapping_cli(root))
  elif name in SAVED:actual=pin(root/BEFORE/SAVED[name])
  elif name in ['src/main/java/org/jlinalg/cli/BismarkRuntime.java','src/main/java/org/jlinalg/cli/NextflowProcess.java']:actual=yap['source_pins'][name];expected=actual;require(pin(root/name)==actual,'Current shared runtime differs from all-six-context YAP qualification')
  elif name=='src/test/java/org/jlinalg/cli/NextflowSessionProcessTest.java':actual=q['source_pins'][name];expected=actual;require(pin(root/name)==actual,'Current informational-probe test differs from actual public-dispatch build')
  else:actual=pin(root/name)
  require(actual==expected,'Prior Bismark scientific source changed: '+name)

def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in[0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 audit=read(root/SOURCE_REVIEW)
 require(audit['status']=='PASS250_PRIMARY_XML_FIVE_USES_FOUR_SOFTWARE_CONTEXTS_NINE_BIOLOGY_ALIASES'and len(audit['sources'])==250 and len(audit['contexts'])==4 and len(audit['excluded_biology_alias_contexts'])==9 and len(audit['other_structures'])==5 and audit['new_family_credit']==audit['new_review_credit']==0,'Whole source census differs')
 require({(x['paper_id'],x['paragraph_index'])for x in audit['contexts']}==source.SOFTWARE_CONTEXTS and {(x['paper_id'],x['paragraph_index'])for x in audit['excluded_biology_alias_contexts']}==source.GENE_CONTEXTS,'Whole source context identities differ')
 require({(x['paper_id'],x['location'],x['index']):(x['xml_node_sha256'],x['classification'])for x in audit['other_structures']}==source.OTHER_CONTEXTS,'Whole manually reviewed nonparagraph census differs')
 require(audit['all_XML_text_and_tail_nodes_checked']is True and len(audit['additional_XML_text_contexts'])==18 and {(x['paper_id'],x['tag'],x['part'],x['xml_node_sha256']):x['classification']for x in audit['additional_XML_text_contexts']}==source.ADDITIONAL_CONTEXTS,'Whole remaining XML text census differs')
 roles={(x['paper_id'],x['tool_id']):x for x in audit['roles']};reviews={(x['pmcid'],x['tool_id']):x for x in audit['prepared_reviews']}
 require(set(roles)=={('P046','bismark'),('P053','bismark'),('P053','cemba-data'),('P061','bismark'),('P061','cemba-data')}and len(reviews)==3,'Whole role/review population differs')
 old_reviews=copy.deepcopy(ledger['reviews']);previous=[x for x in old_reviews if x['tool_id']in NOTES];old_p061=copy.deepcopy(next(x for x in papers if x['paper_id']=='P061'))
 require(len(previous)==2 and previous==audit['prior_reviews_unchanged']and all(x['pmcid']==old_p061['pmcid']for x in previous),'Both previous P061 reviews must remain unchanged')
 for pid,tid in [('P046','bismark'),('P053','bismark'),('P053','cemba-data')]:
  paper=next(x for x in papers if x['paper_id']==pid);review=reviews[(paper['pmcid'],tid)];role=roles[(pid,tid)];use=next(x for x in paper['tools']if x['tool_id']==tid)
  require(review['doi']==paper['doi']==role['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']==role['anchor']['paragraph_sha256']and review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note']and review['supporting_evidence']==role['supporting_evidence'],'Primary DOI/anchor/role differs')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census');ledger['reviews'].append(copy.deepcopy(review))
 require(ledger['reviews'][:-3]==old_reviews and next(x for x in papers if x['paper_id']=='P061')==old_p061,'Preceding reviews or P061 observations changed')
 for tid,note in NOTES.items():
  tool=next(x for x in inventory if x['id']==tid);require(tool['implementation_status']=='missing'and tool['papers']==MEMBERS[tid],'Original missing-tool membership differs')
  tool.update(current_coverage='upstream-adapter-validated',existing_source=SOURCES[tid],coverage_note=note,implementation_status='upstream-adapter-validated',implementation_source=SOURCES[tid],implementation_scope=note,validation_note=note,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,paper_role_qualification={pid:role for(pid,tool_id),role in roles.items()if tool_id==tid},source_review_status='complete-four-primary-software-contexts; gene-aliases-excluded; preceding-P061-reviews-preserved; scoped-mapping-qualified; whole-paper-review-open')
  definition=next(x for x in registry if x['id']==tid);definition.update(current_coverage='upstream-adapter-validated',existing_source=SOURCES[tid],coverage_note=note)
 summary['implementation_status_counts']['upstream-adapter-validated']+=2;summary['implementation_status_counts']['missing']-=2
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=2
 summary.update(reviewed_tool_uses=2070,pending_tool_use_reviews=674,current_effective_registry=FOLDER+'/REGISTRY.json',bismark_yap_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole transition arithmetic differs')
 after=dict(before)
 for i,value in[(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
 prefix=('# Current Bismark and cemba-data/YAP mapping workflows\n\n'+NOTICE+'\n\n'+source.NOTE_BISMARK+'\n\n'+source.NOTE_YAP+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../bismark-yap-tools.md) and [qualification](../bismark-yap-workflow-validation/QUALIFICATION.json). Earlier notices remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="bismark-yap-workflow-notice"><h2>Current Bismark and YAP mapping workflows</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(source.NOTE_BISMARK)+'</p><p>'+html.escape(source.NOTE_YAP)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="bismark-yap-workflow-notice"'not in page and'<body>'in page,'Repeated or unrecognised development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole embedded predecessor report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_ids=list(NOTES),qualification=Q,source_review=SOURCE_REVIEW,scopes=NOTES,required_action=ACTION,new_family_credit=2,new_native_family_credit=0,new_source_review_credit=3,preserved_prior_reviews=2,all_preceding_reviews_unchanged=True,whole_p061_unchanged=True,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage

def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_BISMARK_YAP_MAPPING_WORKFLOWS',qualification=Q,guide='docs/bismark-yap-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=2,new_native_family_credit=0,new_source_review_credit=3,preserved_prior_reviews=2,all_preceding_reviews_unchanged=True,whole_p061_unchanged=True,raw_primary_text_published=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 tests=read(root/CATALOG_TESTS);require(tests['status']=='PASS_EIGHT_BISMARK_YAP_CATALOG_TESTS'and tests['tests']==8 and tests['failures']==tests['errors']==0,'Eight catalog preservation/refusal tests required')
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact metadata baseline differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide differs');qualified_sources(root,read(root/Q))
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole baseline population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata differs');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==value for n,value in after.items()),'Catalog is not the exact qualified transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Whole registry/coverage/proof differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(len(sums)==983 and set(sums)==set(previous)|{Path(n).name for n in[COMPAT,COVERAGE,PROOF]},'Whole checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==value or n in changed for n,value in previous.items()),'Unrelated checksum differs');verify_sums(root,sums);return totals()

def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission and private receipt required');require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Whole primary-source replay differs');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==980,'Whole predecessor checksum population differs');verify_sums(root,sums)
 q=read(root/Q)
 qualified_sources(root,q)
 require(all((root/name).is_file()for name in CODE),'Complete source/profile/test qualification population required before mutation')
 out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for name,value in before.items():z.writestr(name,value)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all_prior_bytes_archived=True,all_prior2067_reviews_unchanged=True)))
 for i,(name,value)in enumerate(after.items()):
  require((root/name).read_bytes()==before[name],'Concurrent metadata mutation');stage=out/('stage-'+str(i));stage.write_bytes(value);os.replace(stage,root/name)
 for name,value in[(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/name).write_bytes(encoded(value))
 for name in[n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(name).name]=pin(root/name)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(value+'  '+name+newline for name,value in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_TWO_MAPPING_FAMILIES_THREE_NEW_REVIEWS_TWO_PRESERVED',totals=value,checksums=len(sums),whole_goal_complete=False)));return value

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply requires private receipts and the complete primary XML cache');value=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:value=check(a.root.resolve())
  print(json.dumps(value,indent=2))
 except Exception as error:raise SystemExit('FAIL2: no complete catalog admission; preserve source evidence and diagnose in a NEW attempt: '+str(error))
