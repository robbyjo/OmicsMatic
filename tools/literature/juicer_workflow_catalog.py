# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""One scoped original Juicer CPU family; exact previous reviews and source hashes retained."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import juicer_qc_catalog as prior
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/juicer-workflow-admission';VALIDATION='docs/literature/juicer-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI='src/main/java/org/jlinalg/cli/JLinAlgCli.java';OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt'
COMPAT=DATA+'/juicer-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/juicer-workflow-coverage.json';PROOF=DATA+'/juicer-workflow-validation.json'
JAVA=('Bundle','DedupAudit','FullAudit','IndexAudit','MapsAudit','Request','Runtime','SamAudit','ToolsCli','Workflow')
ASSETS=('LOCK.json','bind_runtime.py','SETUP.md','request-example.json','LICENSE-Juicer.txt','LICENSE-Juicebox.txt','LICENSE-BWA-bntseq.txt','LICENSE-BWA-GPL.txt')
DRIVERS=('OriginalJuicerHicWitnessV2.java','OriginalJuicerNormalizationState.java','NativeJuicerHicWitness.java','JuicerCompleteMapAudit.java','JuicerCompleteAlignmentAudit.java','JuicerDedupReferenceAudit.java')
CODE=['tools/literature/juicer_workflow_catalog.py','tools/literature/test_juicer_workflow_catalog.py','docs/juicer-tools.md',CLI,OLD_CLI,Q]+['src/main/java/org/jlinalg/cli/Juicer'+n+'.java'for n in JAVA]+['src/main/java/org/jlinalg/omics/contact/JuicerHic8.java','src/test/java/org/jlinalg/omics/contact/JuicerHic8Test.java','src/test/java/org/jlinalg/cli/JuicerToolsCliTest.java']+['src/main/resources/org/jlinalg/omics/juicer16-workflow/'+n for n in ASSETS]+[VALIDATION+'/drivers/'+n for n in DRIVERS]
NOTE='Scoped complete unmodified original Juicer CPU1.6 FASTQ-to-base-pair-map workflow with classic BWA0.7.17-r1188, original Tools1.19.02 and separate Java8. Explicit raw and normalized operations retain the whole read/reference population, original default grids and every source output. Native Java checks every reference/packed-index base, full FASTQ/SAM identity/order/quality/CIGAR/NM/MD/multiplicity, source restriction coordinate, normal-contact duplicate decision and raw map cell. Complete original500000-pair/236-contig and independent generated726000-pair/two-contig controls remain intact. Unavailable source normalization remains FAIL2/unreportable; an explicit new raw analysis certifies raw maps only and never relabels a failed normalized analysis. Complete .hic source/native witnesses preserve every matrix/expected/vector bit and all four source codecs. Historical1.5, author-unreported editions, explicit CPU HiCCUPS, SCALE downstream callers, chimeric/collision interpretation, native normalization refitting/convergence and whole-paper biological QC remain separately qualified or pending.'
ACTION='Read docs/juicer-tools.md, WARNINGS.md, analysis-status.json, every original process log and native-audit/*/normalizations.json. Choose explicit raw or normalized scope before analysis. Missing/forbidden prerequisites or unqualified requested branches: SKIP3/exit3; skip dependent analysis and prepare a permitted exact runtime separately. Invalid data, integrity/resource failure, empty maps or unavailable requested normalization: FAIL2/exit2, no complete result for that operation. Raw success never admits unavailable normalized views. Default GPU HiCCUPS is explicitly skipped in this CPU profile; original Arrowhead can report sparse maps without domains. Retain all original/failed inputs, outputs, runtimes, exact producing JARs and actual scientific driver classes. Diagnose before NEW output without source patches, input/reference subsets, identifier/NaN repairs, silent scientific setting changes or old-identity refresh. Cell Ranger remains excluded; MaxQuant remains skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2743 observations;2045 reviewed uses and698 pending. There are191 scoped families(37native,154upstream) and241 missing labels. This checkpoint adds one scoped upstream family and zero new source-review or native-family credit. The full250-paper objective remains active.'

def totals():
 value=prior.totals();value.update(scoped_families=191,upstream=154,missing_labels=241);return value

def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("hicpro-tools"))\n            return HicProToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("juicer-tools"))\n            return JuicerToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help=b'              java -jar omicsmatic-<version>.jar hicpro-tools --help\n'
 require(before.count(anchor)==before.count(help)==1,'Original exact dispatcher/help anchor differs')
 require(after==before.replace(anchor,anchor+added,1).replace(help,help+b'              java -jar omicsmatic-<version>.jar juicer-tools --help\n',1),'Only exact Juicer dispatcher/help insertions may use the predecessor inverse')

def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   raw=b''.join(old[i:j]);chunk=b''.join(new[a:b]);require(op=='insert'and not raw,'Scientific source changes cannot use a dispatcher inverse');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Exact two-insertion Juicer dispatcher inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='juicer',scope='Only literal Juicer dispatcher/help insertions. No scientific source waiver or prior hash refresh.',paths=[row])

class PriorRoot:
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()

def predecessor(root,before):
 compatibility(root);view=PriorRoot(root);require(prior.check(view)==prior.totals(),'Complete admitted predecessor differs through exact dispatcher inverse')
 require(before=={name:(root/name).read_bytes()for name in META},'Current complete prior metadata changed during source validation')
 registry=read(root/prior.FOLDER/'REGISTRY.json');require(len(registry)==492,'Complete prior provider population changed');return registry

def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_JUICER16_CPU_RAW_AND_NORMALIZED_WORKFLOW','Scoped workflow qualification missing')
 require(q['original_source_commit']=='f866383d66f780d98de2c1267703b4d3473f6250'and q['original_tools_jar']==dict(bytes=36139200,sha256='6c39ff8c4b02d4b967ec5214b011b1584f1fed2725e1ff30d463d1a225ea8037'),'Exact original source/Tools binary changed')
 require(q['classic_bwa_version']=='0.7.17-r1188'and q['original_java8_version']=='1.8.0_514-b01','Original dependency editions changed')
 require(q['complete_original_pairs']==500000 and q['complete_original_reference_contigs']==236 and q['complete_original_reference_bases']==11375394,'Whole original control was replaced/subset')
 require(q['complete_generated_pairs']==726000 and q['complete_generated_reference_contigs']==2 and q['complete_generated_reference_bases']==19999998,'Whole independent generated control changed')
 require(q['java_tests']==21 and q['native_immutable_hosts']==['Linux','Windows']and q['complete_source_decoder_maps']==5 and q['all_original_codecs_covered']==4,'Full test/codec/native-host population differs')
 require(q['runtime_regular_files']==601 and q['runtime_links']==6 and q['locale_files']==12 and q['critical_host_files']==113,'Exact runtime prerequisite population changed')
 require(q['complete_original_AWK_fixture_rows']==15 and q['original_AWK_duplicate_modes']==['WOBBLE4','EXACT'],'Complete duplicate source branches missing')
 for field in ['complete_original_raw_CLI_admitted','complete_original_normalized_CLI_FAIL2','complete_generated_normalized_CLI_admitted','previous_failed_normalized_attempts_preserved','all_raw_cells_independently_reaggregated','all_original_reference_SAM_rows_audited','immutable_bundle_tampering_withheld','missing_runtime_SKIPPED3','corrupted_binding_copy_FAIL2','unsupported_branch_SKIPPED3','whole_capacity_failure_FAIL2','all_actual_scientific_JARs_and_driver_classes_retained','exact_qualified_codec_and_duplicate_class_bridges','no_upstream_source_patches','no_read_or_reference_subsets','no_original_identifier_NaN_or_golden_repairs','no_old_saved_identity_refresh','development_literature_pages_not_published']:
  require(q.get(field)is True,'Required complete workflow proof missing: '+field)
 require(q['qualified_enzyme_profiles']==['HindIII','DpnII','MboI']and q['original_NcoI_generator_failure_preserved']is True and q['new_NcoI_requests_SKIPPED3']is True,'Advertised/source-unsupported enzyme qualification differs')
 require(q['native_normalization_refit']is False and q['independent_normalization_convergence_proved']is False and q['whole_paper_reproduced']is False and q['whole_goal_complete']is False,'Scope or whole-goal completion overstated')

def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in(0,1,2,7)];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry);old_inventory=copy.deepcopy(inventory)
 tool=next(t for t in inventory if t['id']=='juicer');require(tool['implementation_status']=='missing'and tool['papers']==['P101','P102','P109','P195'],'Exactly one missing four-use Juicer family required')
 tool.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/JuicerToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/JuicerToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_status='four-prior-primary-role-reviews; scoped-original-CPU16-runtime-qualified; historical-and-downstream-scopes-pending')
 definition=next(t for t in registry if t['id']=='juicer');require(definition['current_coverage']=='missing','Prior provider Juicer coverage changed');definition.update(current_coverage='upstream-adapter-validated',existing_source=tool['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(current_effective_registry=FOLDER+'/REGISTRY.json',juicer_workflow_qualification=Q)
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole proposed workflow accounting differs');require(all(a==b for a,b in zip(old_inventory,inventory,strict=True)if a['id']!='juicer'),'Unrelated inventory changed')
 after=dict(before);after[META[1]]=encoded(inventory);after[META[2]]=encoded(summary)
 prefix=('# Current original Juicer CPU workflow\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [qualification](../juicer-workflow-validation/QUALIFICATION.json) and [guide](../../juicer-tools.md). Earlier checkpoint notes remain retained history. The effective registry identifies current scoped availability.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="juicer-workflow-notice"><h2>Original Juicer CPU workflow</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="juicer-workflow-notice"'not in page and'<body>'in page,'Repeated/unexpected development report structure')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=papers,tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior complete embedded report differs')
   payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='juicer',qualification=Q,source_review=tool['source_review_qualification'],scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,source_use_versions_preserved=True,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage

def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_JUICER16_CPU_RAW_AND_NORMALIZED_WORKFLOW',qualification=Q,guide='docs/juicer-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,raw_source_text_published=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact new workflow baseline changed');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified workflow/source/guide bytes changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:require(set(archive.namelist())==set(META),'Whole archived metadata population changed');before={n:archive.read(n)for n in META}
 require({n:identity(raw)for n,raw in before.items()}==base['metadata'],'Exact saved metadata bytes changed')
 # Reconstruct the complete archived predecessor with its exact literal
 # dispatcher inverse, without filesystem writes or a source-hash refresh.
 view=PriorRoot(root);priorFolder=root/prior.FOLDER;oldBase=read(priorFolder/'BASELINE.json')
 require(pin(priorFolder/'metadata-before.zip')==oldBase['archive']and pin(priorFolder/'PREVIOUS-SHA256SUMS')==oldBase['previous_checksums'],'Prior QC/review archive changed')
 require({n:pin(view/n)for n in prior.CODE}==oldBase['sources'],'Prior QC/review sources changed')
 with zipfile.ZipFile(priorFolder/'metadata-before.zip')as archive:older={n:archive.read(n)for n in META}
 require({n:identity(raw)for n,raw in older.items()}==oldBase['metadata'],'Prior QC archived metadata changed')
 oldRegistry=prior.predecessor(view,older);expected,oldRegistry,_=prior.transition(view,older,oldRegistry,read(root/prior.Q))
 require(before==expected and read(priorFolder/'REGISTRY.json')==oldRegistry,'Complete exact QC/review predecessor transition differs')
 after,registry,coverage=transition(root,before,oldRegistry,read(root/Q));require(all((root/n).read_bytes()==raw for n,raw in after.items()),'Current catalog is not exact qualified workflow transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Registry/coverage/proof/dispatcher inverse differs')
 require(after[META[0]]==before[META[0]]and after[META[7]]==before[META[7]],'Original observations or reviewed-use prefix changed');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in [COMPAT,COVERAGE,PROOF]},'Complete checksum population changed');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated retained checksum changed');verify_sums(root,sums);return totals()

def apply(root,private,out):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission/private receipt paths required');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==956,'Complete predecessor checksum population changed');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for n,raw in before.items():archive.writestr(n,raw)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(raw)for n,raw in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(raw)for n,raw in before.items()},after={n:identity(raw)for n,raw in after.items()},totals=totals(),prior_reviews_unchanged=True)))
 for i,(n,raw)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent catalog mutation');stage=out/('stage-'+str(i));stage.write_bytes(raw);os.replace(stage,root/n)
 for n,value in [(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(value))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(value+'  '+n+newline for n,value in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_SCOPED_ORIGINAL_JUICER_WORKFLOW_ONE_FAMILY_ZERO_NEW_REVIEWS',totals=result,checksums=len(sums),whole_goal_complete=False)));return result

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out,'Apply requires private evidence and NEW receipt paths');value=apply(a.root.resolve(),a.private.resolve(),a.out.resolve())
  else:value=check(a.root.resolve())
  print(json.dumps(value,indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete Juicer workflow admission; preserve old evidence and diagnose in a NEW attempt: '+str(failure))
