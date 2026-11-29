"""Admit one scoped original SAIGE-GENE family; retain exact prior science and source roles."""
import argparse,base64,copy,difflib,gzip,html,json,os,re,zipfile
from pathlib import Path
import bwa_mem2_catalog as prior
import bwa_mem2_current_catalog as portable
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from catalog_source_integrity import digest,reverse_delta
from ascat_catalog import checksums,verify_sums

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/saige-gene-workflow-validation';Q=FOLDER+'/QUALIFICATION.json'
CLI='src/main/java/org/jlinalg/cli/JLinAlgCli.java';OLD_CLI=FOLDER+'/JLinAlgCli-before.java.txt'
COMPAT=DATA+'/saige-gene-dispatch-shared-source-compatibility.json'
COVERAGE=DATA+'/saige-gene-workflow-coverage.json';PROOF=DATA+'/saige-gene-workflow-validation.json'
JAVA=('Groups','Masks','Inputs','Audit','Recorded','Bundle','ToolsCli')
TESTS=('Groups','Masks','ToolsCli')
CODE=['tools/literature/saige_gene_catalog.py','tools/literature/test_saige_gene_catalog.py','docs/saige-gene-tools.md',CLI,OLD_CLI]+['src/main/java/org/jlinalg/cli/SaigeGene'+n+'.java'for n in JAVA]+['src/test/java/org/jlinalg/cli/SaigeGene'+n+'Test.java'for n in TESTS]
NOTE='Scoped original SAIGE1.5.2 gene burden/SKAT-O execution on complete diploid-autosomal PLINK inputs and qualified whole typed null models, with native Java literal gene-file grammar, complete cohort/member/mask/omission ledgers, source-ordered marker identities, post-imputation gene QC, weighted per-person MAX ultra-rare collapse, rare/ultra-rare counts and canonical withholding. Five original full/sparse binary/quantitative/beta/equal/custom-positive source profiles cover474rows;104rows are unreportable and withheld, including all100quantitative-sparse rows after77PCG failures and two infinite-SE masks plus their dependent summaries. Five whole-input source replays and Windows/Linux native verification preserve every original output byte. SKAT/SKAT-O/Cauchy/SPA/PCG, mixed-model estimation and effects remain upstream; no independent estimator/calibration or historical/full-paper equivalence is claimed. P106 compares SAIGE-GENE+ against Meta-SAIGE across UKB binary/continuous traits; P141 uses gene burden/SKAT-O selection for rare-variant PRS. Neither paper established its exact software version. Meta-SAIGE, PRS training, source author data/annotations/settings, conditional/dosage/nonautosomal/signed-weight and tied-position profiles remain separate. Native helpers earn no additional family credit.'
ACTION='Read WARNINGS.md, gene-result-audit.tsv and every original log. Missing/forbidden/changed original runtime dependencies mean SKIP3/exit3 and the dependent analysis is skipped; permitted installation is a separate explicit setup command. FAIL2/exit2 admits no complete result after invalid input/source/process/integrity/capacity failure. Explicit non_estimable retention withholds P/effect/SE fields, preserves original rows and can yield no reportable associations; missing statistics are not zero/null evidence. Known original sparse-triangle storage does not certify valid covariance; assess numerical/calibration suitability and do not repair stored matrices silently. Retain complete original inputs/models/outputs, failed attempts and exact producing JARs. Resolve the named cause before NEW output; never subset data, repair IDs, change expected source results or refresh saved identities to pass.'

def totals():
 result=prior.totals();result.update(scoped_families=189,upstream=152,missing_labels=243);return result

def dispatch_bytes(before,after):
 old=b'        if (arguments.length > 0 && arguments[0].equals("saige-tools"))\n            return SaigeToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("saige-gene-tools"))\n            return SaigeGeneToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help=b'              java -jar omicsmatic-<version>.jar saige-tools --help\n'
 require(before.count(old)==1 and before.count(help)==1,'Exact prior SAIGE dispatch/help anchors differ')
 require(after==before.replace(old,old+added,1).replace(help,help+b'              java -jar omicsmatic-<version>.jar saige-gene-tools --help\n',1),'Only the two reviewed literal gene dispatch/help insertions are permitted')

def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);edits=[]
 old,new=before.splitlines(keepends=True),after.splitlines(keepends=True)
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   raw=b''.join(old[i:j]);chunk=b''.join(new[a:b]);require(op=='insert'and raw==b'','Only pure dispatch/help insertions may use this inverse');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=len(raw),before_chunk_sha256=digest(raw),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Exact two-insertion dispatch inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='saige-gene',scope='Only literal SAIGE-GENE branch and help insertions; original dispatcher bytes retained. No scientific source compatibility waiver.',paths=[row])

class PriorRoot:
 """Only the precisely inverted shared dispatcher uses its retained original bytes."""
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()

def predecessor(root,before):
 view=PriorRoot(root);folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(read(root/COMPAT)==compatibility(root),'Reviewed dispatch inverse differs')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/prior.Q)==base['qualification'],'Prior BWA-MEM2 baseline/qualification changed')
 require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior qualified workflow source differs beyond the reviewed dispatcher inverse')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Complete prior metadata population differs');older={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Exact prior archived bytes differ')
 record=read(root/portable.SUPPLEMENT)
 require(record['status']=='PASS_EXACT_DISPATCH_INVERSE_GZIP_REPRESENTATION_PORTABILITY_ONLY'and record['scientific_identities_or_original_sources_refreshed']is False and record['failed_Linux_catalog_attempt_retained']is True,'Original catalog portability scope differs')
 require(record['sources']=={n:pin(root/n)for n in portable.CODE},'Frozen portable checker/test changed')
 require(all((identity(before[n])if n in before else pin(view/n))==v for n,v in record['unchanged_original_admission'].items()),'Frozen original admission/source changed')
 with portable.metadata_encoding_context():
  registry=prior.predecessor(view,older);expected,registry=prior.transition(view,older,registry,read(root/prior.Q))
 require(before==expected and read(folder/'REGISTRY.json')==registry,'Complete prior scoped BWA-MEM2 transition differs');return registry

def qualification(root,q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_SAIGE_GENE_SOURCE_AND_NATIVE_WORKFLOW','Gene qualification scope differs')
 require(q['original_version']=='1.5.2'and q['original_source_commit']=='365deeff9149fc2b5a66da8fa3799637bcb30af3','Exact original source differs')
 require(q['source_profiles']==5 and q['source_rows']==474 and q['unreportable_rows_statistics_withheld']==104,'Complete original source/admission population differs')
 require(q['linux_native_profiles']==5 and q['windows_native_profiles']==5 and q['fresh_whole_input_replays']==5 and q['replay_native_hosts']==['Linux','Windows'],'Whole native/replay population differs')
 require(q['original_format_cases']==18 and q['format_native_hosts']==['Linux','Windows']and q['format_classes_identical_to_current_producer']is True,'Literal original gene grammar lineage differs')
 require(q['new_gene_unit_tests']==dict(tests=28,failures=0,errors=0,skipped=0)and q['all_SAIGE_unit_tests']==dict(tests=118,failures=0,errors=0,skipped=0),'Native/request/global tests differ')
 require(q['public_refusal_controls']==10 and q['expected_SKIP3']==2 and q['expected_FAIL2']==8 and q['semantic_controls_per_host']==6 and q['semantic_control_hosts']==['Linux','Windows'],'Refusal/withholding population differs')
 require(q['global_dispatch']['fresh_source_profiles']==3 and q['global_dispatch']['native_hosts']==['Linux','Windows']and q['global_dispatch']['all_other_packaged_classes_identical']is True and q['global_dispatch']['wrong_original_producer_FAIL2']==1 and q['global_dispatch']['Windows_source_SKIP3']==1,'Final global/exact-producer qualification differs')
 require(q['quantitative_sparse_original_PCG_failures']==77 and q['quantitative_sparse_rows_withheld']==100 and q['infinite_SE_masks_and_dependent_Cauchy_summaries_withheld']==4,'Original numerical limitations were hidden or repaired')
 require(q['signed_weight_original_source_failure_retained']is True and q['old_OS_runtime_mismatch_and_fresh_unmodified_runtime_both_retained']is True and q['invalidated_zero_unreportable_test_assumption_retained']is True,'Original failures or training/runtime provenance removed')
 require(q['all_original_source_runtime_and_failed_attempts_retained']is True and q['new_family_credit']==1 and q['new_native_family_credit']==0 and q['new_source_review_credit']==0,'Unsupported credit or missing retained evidence')
 require(q['all_parameter_combinations_qualified']is False and q['whole_paper_reproduced']is False and q['whole_goal_complete']is False and q['native_independent_estimator_refit']is False,'Unsupported scientific completion claim')
 require(all(pin(root/n)==value for n,value in q['compiled_sources'].items()),'Qualified compiled source/resource differs; retain exact original JARs and use NEW qualification')

def coverage(papers):
 rows=[dict(paper_id=p['paper_id'],pmcid=p['pmcid'],doi=p['doi'],original_reviewed_use=u,current_workflow_qualification=Q,author_annotation_model_preparation_and_whole_recipe_reproduced=False)for p in papers for u in p['tools']if u['tool_id']=='saige-gene']
 require([r['paper_id']for r in rows]==['P106','P141'],'Whole reviewed SAIGE-GENE source-role population differs')
 return dict(schema_version=1,tool_id='saige-gene',qualification=Q,roles=rows,original_paper_and_review_bytes_retained=True,old_pending_scope_notes_are_historical_current_availability_in_registry=True,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,whole_paper_reproduced=False,whole_goal_complete=False)

def transition(root,before,registry,q):
 qualification(root,q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in(0,1,2,7)]
 require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Complete predecessor arithmetic differs');coverage(papers)
 inventory,summary,registry=map(copy.deepcopy,(inventory,summary,registry));target=next(t for t in inventory if t['id']=='saige-gene')
 require(target['implementation_status']=='missing'and target['papers']==['P106','P141'],'Exactly one missing two-paper SAIGE-GENE family required')
 target.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/SaigeGeneToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/SaigeGeneToolsCli.java',implementation_scope=NOTE,validation_note='28 gene unit tests and118 total SAIGE tests;5 complete original source profiles/474rows,104unreportable rows withheld,5 Windows/Linux native checks,5 strict whole-input replays and10 public controls. Six native semantic controls per host and3 final global source/native profiles preserve every other packaged class. Historical author versions, independent estimator/calibration and full papers remain unqualified.',workflow_qualification=Q)
 definition=next(t for t in registry if t['id']=='saige-gene');require(definition['current_coverage']=='missing','Prior provider coverage differs');definition.update(current_coverage=target['current_coverage'],existing_source=target['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1;summary['integration_family_counts'].update(scoped=189,upstream=152,including_existing_adapters=190);summary.update(current_effective_registry=FOLDER+'/REGISTRY.json',saige_gene_workflow_qualification=Q)
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Proposed whole-catalog arithmetic differs');old={t['id']:t for t in json.loads(before[META[1]])};require(all(t==old[t['id']]for t in inventory if t['id']!='saige-gene'),'Unrelated tool changed')
 after=dict(before)
 for i,value in((1,inventory),(2,summary)):after[META[i]]=encoded(value)
 notice='250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;189 scoped families(37native,152upstream);243missing labels. One scoped SAIGE-GENE family added; zero paper/source-review or additional native-family credit.'
 preface=('# Current scoped SAIGE-GENE workflow\n\n'+notice+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [qualification](../saige-gene-workflow-validation/QUALIFICATION.json), [current source-role coverage](saige-gene-workflow-coverage.json) and [guide](../../saige-gene-tools.md). Frozen paper/review bytes and earlier pending-implementation notes are retained as history; the effective registry gives current availability.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=preface+before[name]
 aside='<aside id="saige-gene-workflow-notice"><h2>Scoped original SAIGE-GENE workflow</h2><p>'+html.escape(notice)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="saige-gene-workflow-notice"'not in page and'<body>'in page,'Unexpected/repeated report structure')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=papers,tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior embedded complete report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 require(after[META[0]]==before[META[0]]and after[META[7]]==before[META[7]],'Frozen source paper/review bytes changed');return after,registry

def proof_record():return dict(schema_version=1,status='PASS_ONE_SCOPED_SAIGE_GENE_FAMILY_CATALOG_ADMISSION',totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,original_full_paper_analyses_reexecuted=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/Q)==base['qualification'],'Original SAIGE-GENE baseline/qualification differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Frozen scoped code/docs changed; use retained exact matching entrypoint')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Complete prior metadata population differs');before={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Exact prior metadata bytes differ');registry=predecessor(root,before);after,registry=transition(root,before,registry,read(root/Q))
 require(all((root/n).read_bytes()==v for n,v in after.items())and read(folder/'REGISTRY.json')==registry,'Complete saved catalog/registry differs');require(read(root/COVERAGE)==coverage(json.loads(after[META[0]]))and read(root/PROOF)==proof_record(),'Coverage/admission scope differs')
 require(validate(*[json.loads(after[META[i]])for i in(0,1,2,7)],registry)==totals(),'Whole arithmetic differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 old=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());current=checksums((root/DATA/'SHA256SUMS').read_bytes());require(len(old)==946 and len(current)==949 and set(current)==set(old)|{Path(n).name for n in(COVERAGE,PROOF,COMPAT)},'Complete checksum population differs');allowed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(current[n]==v or n in allowed for n,v in old.items()),'Unrelated checksum refreshed');verify_sums(root,current);return totals()

def apply(root,private,out):
 folder=root/FOLDER;require(not(folder/'BASELINE.json').exists()and out.is_relative_to(private)and not out.exists(),'NEW owned catalog/evidence output required')
 descriptor=compatibility(root);require(not(root/COMPAT).exists(),'Do not overwrite dispatcher compatibility');(root/COMPAT).write_bytes(encoded(descriptor))
 with portable.metadata_encoding_context():prior.check(PriorRoot(root))
 q=read(private/'final-qualification-1/QUALIFICATION.json');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry=transition(root,before,registry,q);previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==946,'Complete predecessor946 checksums required');verify_sums(root,sums);out.mkdir();(root/Q).write_bytes(encoded(q))
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for n,v in before.items():archive.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},qualification=pin(root/Q),sources={n:pin(root/n)for n in CODE})));(out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals())))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent metadata edit: '+n)
  if v!=before[n]:stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 (folder/'REGISTRY.json').write_bytes(encoded(registry));(root/COVERAGE).write_bytes(encoded(coverage(json.loads(after[META[0]]))));(root/PROOF).write_bytes(encoded(proof_record()))
 for n in[n for n in META if n.startswith(DATA+'/')]+[COVERAGE,PROOF,COMPAT]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_SCOPED_SAIGE_GENE_FAMILY_ADMITTED',totals=result,checksums=len(sums),literature_pages_published=False,whole_goal_complete=False)));return result

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--apply',action='store_true');args=parser.parse_args()
 try:
  if args.apply:require(args.private is not None and args.out is not None,'Retained whole private qualification and NEW receipt required');result=apply(args.root.resolve(),args.private.resolve(),args.out.resolve())
  else:result=check(args.root.resolve())
  print(json.dumps(result,indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete scoped SAIGE-GENE catalog admission; preserve original science/metadata/failures and resolve the named cause: '+str(failure))
