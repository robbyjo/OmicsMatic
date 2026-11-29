"""Admit one scoped original BWA-MEM2 family; retain exact prior science and source roles."""
import argparse,base64,copy,difflib,gzip,html,json,os,re,zipfile
from pathlib import Path
import starsolo_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from catalog_source_integrity import digest,reverse_delta
from ascat_catalog import checksums,verify_sums

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/bwa-mem2-workflow-validation';Q=FOLDER+'/QUALIFICATION.json'
CLI='src/main/java/org/jlinalg/cli/JLinAlgCli.java';OLD_CLI=FOLDER+'/JLinAlgCli-before.java.txt'
COMPAT=DATA+'/bwa-mem2-dispatch-shared-source-compatibility.json'
COVERAGE=DATA+'/bwa-mem2-workflow-coverage.json';PROOF=DATA+'/bwa-mem2-workflow-validation.json'
JAVA=('Nucleotides','Io','Reference','Fastq','SamAudit','Runtime','Request','Files','Workflow','Bundle','ToolsCli')
TESTS=('Nucleotides','Reference','Fastq','SamAudit','Runtime','Request')
CODE=['tools/literature/bwa_mem2_catalog.py','tools/literature/test_bwa_mem2_catalog.py','docs/bwa-mem2-tools.md',CLI,OLD_CLI]+['src/main/java/org/jlinalg/cli/BwaMem2'+n+'.java'for n in JAVA]+['src/test/java/org/jlinalg/cli/BwaMem2'+n+'Test.java'for n in TESTS]+['src/main/resources/org/jlinalg/omics/bwa-mem2/'+n for n in('PROFILES.json','BWA-MEM2-LICENSE.txt','BNTSEQ-NOTICE.txt')]
NOTE='Scoped original BWA-MEM2 2.2.1/2.3 Linux x86_64 complete-reference indexing and single/paired FASTQ alignment, with native Java full FASTA/ANN/AMB/PAC/both-strand0123, original read/mate/quality/clip/order and SAM/CIGAR/NM/MD audits. Four full original index profiles and16 alignment profiles passed independent original-source comparisons and Linux/Windows immutable native verification; four whole-input replays passed strict component/SAM-data-byte comparisons. Original2.3 retains a2.2.1 banner and SAM version; all original payload identities select the release. The generated fixtures are not author biological data. Original unknown-reference seed11 filler, any-terminal-/digit name projection, secondary missing SEQ/QUAL and AS/XS/SA/MAPQ confidence scope remain explicit. P0332.2.1-Y sex-specific hg38/T2T references, P0652.2.1 augmented hg38 ATAC/ChIP and P1712.3 Kronos/LUSH roles are preserved. Author reference construction, historical settings, trimming/filtering/downstream pipelines, unqualified parameter combinations and whole papers remain outside scope. Native components receive zero extra family credit.'
ACTION='Inspect WARNINGS.md, FAILURE.json, complete original stderr and native reports. Missing/forbidden exact prerequisites are SKIP3/exit3: skip the dependent analysis and prepare the exact permitted complete runtime separately. Invalid input, source, integrity or capacity failure is FAIL2/exit2 with no complete result. Retain all original inputs, outputs, failed attempts and exact producing JARs; resolve the named cause before NEW output. Never reduce references/indexes/reads, repair identifiers or version banners, replace unknown bases, refresh saved identities or alter expected results to pass. Unknown-reference filler is not biological sequence; unmapped/unreported fields give no negative biological evidence. Native audits do not recompute alignment confidence or prove optimal/unique mapping.'

def totals():
 result=prior.totals();result.update(scoped_families=188,upstream=151,missing_labels=244);return result

def dispatch_bytes(before,after):
 old=b'        if (arguments.length > 0 && arguments[0].equals("starsolo-tools"))\n            return StarSoloToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("bwa-mem2-tools"))\n            return BwaMem2ToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 help=b'              java -jar omicsmatic-<version>.jar starsolo-tools --help\n'
 require(before.count(old)==1 and before.count(help)==1,'Exact prior dispatch/help anchors differ')
 require(after==before.replace(old,old+added,1).replace(help,help+b'              java -jar omicsmatic-<version>.jar bwa-mem2-tools --help\n',1),'Only the two reviewed literal BWA-MEM2 dispatch/help insertions are permitted')

def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);edits=[]
 old,new=before.splitlines(keepends=True),after.splitlines(keepends=True)
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   raw=b''.join(old[i:j]);chunk=b''.join(new[a:b]);edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=len(raw),before_chunk_sha256=digest(raw),before_gzip_base64=base64.b64encode(gzip.compress(raw,mtime=0)).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'Exact two-insertion dispatch inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='bwa-mem2',scope='Only literal BWA-MEM2 branch and help insertions; original dispatcher bytes retained. No scientific source compatibility waiver.',paths=[row])

class PriorRoot:
 """Only the precisely inverted shared dispatcher uses its retained original bytes."""
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()

def predecessor(root,before):
 view=PriorRoot(root);folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(read(root/COMPAT)==compatibility(root),'Reviewed dispatch inverse differs')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/prior.Q)==base['qualification'],'Prior STARsolo baseline/qualification changed')
 require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior qualified workflow source differs beyond the reviewed dispatcher inverse')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Complete prior metadata population differs');older={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Exact prior archived bytes differ')
 registry=prior.predecessor(view,older);expected,registry=prior.transition(view,older,registry,read(root/prior.Q))
 require(before==expected and read(folder/'REGISTRY.json')==registry,'Complete prior scoped STARsolo transition differs');return registry

def qualification(root,q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_BWA_MEM2_SOURCE_AND_NATIVE_WORKFLOW','BWA-MEM2 qualification scope differs')
 require(q['original_releases']==['2.2.1','2.3']and q['source_index_profiles']==4 and q['source_alignment_profiles']==16 and q['linux_native_profiles']==20 and q['windows_native_profiles']==20,'Complete genuine source/native population differs')
 require(q['fresh_whole_input_replays']==4 and q['public_refusal_controls']==14 and q['expected_SKIP3']==4 and q['expected_FAIL2']==10,'Original replay/refusal population differs')
 require(q['unit_tests']==dict(tests=21,failures=0,errors=0,skipped=0),'Native/request/runtime tests differ')
 require(q['global_dispatch']['fresh_source_profiles']==3 and q['global_dispatch']['native_hosts']==['Linux','Windows']and q['global_dispatch']['all_BWA_classes_and_resources_identical_to_original_profile_producer']is True and q['global_dispatch']['wrong_original_producer_FAIL2']==1 and q['global_dispatch']['Windows_source_SKIP3']==1,'Final dispatch and exact-producer admission differs')
 require(q['official_2_3_original_banner_preserved']=='2.2.1'and q['all_original_source_runtime_and_failed_attempts_retained']is True and q['new_family_credit']==1 and q['new_native_family_credit']==0 and q['new_source_review_credit']==0,'Original metadata, retained failure or credit scope differs')
 require(q['all_parameter_combinations_qualified']is False and q['whole_paper_reproduced']is False and q['whole_goal_complete']is False,'Unsupported scientific completion claim')
 require(all(pin(root/n)==value for n,value in q['compiled_sources'].items()),'Qualified compiled source/resource bytes differ; retain exact producing JARs and use NEW qualification')

def coverage(papers):
 rows=[dict(paper_id=p['paper_id'],pmcid=p['pmcid'],doi=p['doi'],original_reviewed_use=u,current_workflow_qualification=Q,author_reference_construction_and_whole_recipe_reproduced=False)for p in papers for u in p['tools']if u['tool_id']=='bwa-mem2']
 require([r['paper_id']for r in rows]==['P033','P065','P171'],'Whole reviewed BWA-MEM2 source-role population differs')
 return dict(schema_version=1,tool_id='bwa-mem2',qualification=Q,roles=rows,original_paper_and_review_bytes_retained=True,old_pending_scope_notes_are_historical_current_availability_in_registry=True,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,whole_paper_reproduced=False,whole_goal_complete=False)

def transition(root,before,registry,q):
 qualification(root,q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in(0,1,2,7)]
 require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Complete predecessor arithmetic differs');coverage(papers)
 inventory,summary,registry=map(copy.deepcopy,(inventory,summary,registry));target=next(t for t in inventory if t['id']=='bwa-mem2')
 require(target['implementation_status']=='missing'and target['papers']==['P033','P065','P171'],'Exactly one missing three-paper BWA-MEM2 family required')
 target.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/BwaMem2ToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/BwaMem2ToolsCli.java',implementation_scope=NOTE,validation_note='21 unit tests;4 original whole index and16 original alignment profiles,20 Linux/Windows native checks,4 genuine whole-input replays and14 public controls. Final global dispatcher has3 source profiles on unchanged BWA class/resource bytes, both native hosts and separate wrong-producer/Windows-source controls. Whole-paper, biological optimality and unqualified options remain open.',workflow_qualification=Q)
 definition=next(t for t in registry if t['id']=='bwa-mem2');require(definition['current_coverage']=='missing','Prior provider coverage differs');definition.update(current_coverage=target['current_coverage'],existing_source=target['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1;summary['integration_family_counts'].update(scoped=188,upstream=151,including_existing_adapters=189);summary.update(current_effective_registry=FOLDER+'/REGISTRY.json',bwa_mem2_workflow_qualification=Q)
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Proposed whole-catalog arithmetic differs');old={t['id']:t for t in json.loads(before[META[1]])};require(all(t==old[t['id']]for t in inventory if t['id']!='bwa-mem2'),'Unrelated tool changed')
 after=dict(before)
 for i,value in((1,inventory),(2,summary)):after[META[i]]=encoded(value)
 notice='250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;188 scoped families(37native,151upstream);244missing labels. One scoped BWA-MEM2 family added; zero paper/source-review or additional native-family credit.'
 preface=('# Current scoped BWA-MEM2 workflow\n\n'+notice+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [qualification](../bwa-mem2-workflow-validation/QUALIFICATION.json), [current source-role coverage](bwa-mem2-workflow-coverage.json) and [guide](../../bwa-mem2-tools.md). Frozen paper/review bytes and earlier pending-implementation notes are retained as history; the effective registry gives current availability.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=preface+before[name]
 aside='<aside id="bwa-mem2-workflow-notice"><h2>Scoped original BWA-MEM2 workflow</h2><p>'+html.escape(notice)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="bwa-mem2-workflow-notice"'not in page and'<body>'in page,'Unexpected/repeated report structure')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=papers,tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior embedded complete report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 require(after[META[0]]==before[META[0]]and after[META[7]]==before[META[7]],'Frozen source paper/review bytes changed');return after,registry

def proof_record():return dict(schema_version=1,status='PASS_ONE_SCOPED_BWA_MEM2_FAMILY_CATALOG_ADMISSION',totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,original_full_paper_analyses_reexecuted=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/Q)==base['qualification'],'Original BWA-MEM2 baseline/qualification differs');require({n:pin(root/n)for n in CODE}==base['sources'],'Frozen scoped code/docs changed; use retained exact matching entrypoint')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Complete prior metadata population differs');before={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Exact prior metadata bytes differ');registry=predecessor(root,before);after,registry=transition(root,before,registry,read(root/Q))
 require(all((root/n).read_bytes()==v for n,v in after.items())and read(folder/'REGISTRY.json')==registry,'Complete saved catalog/registry differs');require(read(root/COVERAGE)==coverage(json.loads(after[META[0]]))and read(root/PROOF)==proof_record(),'Coverage/admission scope differs')
 require(validate(*[json.loads(after[META[i]])for i in(0,1,2,7)],registry)==totals(),'Whole arithmetic differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 old=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());current=checksums((root/DATA/'SHA256SUMS').read_bytes());require(len(old)==943 and len(current)==946 and set(current)==set(old)|{Path(n).name for n in(COVERAGE,PROOF,COMPAT)},'Complete checksum population differs');allowed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(current[n]==v or n in allowed for n,v in old.items()),'Unrelated checksum refreshed');verify_sums(root,current);return totals()

def apply(root,private,out):
 folder=root/FOLDER;require(not(folder/'BASELINE.json').exists()and out.is_relative_to(private)and not out.exists(),'NEW owned catalog/evidence output required')
 descriptor=compatibility(root);require(not(root/COMPAT).exists(),'Do not overwrite dispatcher compatibility');(root/COMPAT).write_bytes(encoded(descriptor));prior.check(PriorRoot(root))
 q=read(private/'final-qualification-1/QUALIFICATION.json');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry=transition(root,before,registry,q);previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==943,'Complete predecessor943 checksums required');verify_sums(root,sums);out.mkdir();(root/Q).write_bytes(encoded(q))
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for n,v in before.items():archive.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},qualification=pin(root/Q),sources={n:pin(root/n)for n in CODE})));(out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals())))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent metadata edit: '+n)
  if v!=before[n]:stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 (folder/'REGISTRY.json').write_bytes(encoded(registry));(root/COVERAGE).write_bytes(encoded(coverage(json.loads(after[META[0]]))));(root/PROOF).write_bytes(encoded(proof_record()))
 for n in[n for n in META if n.startswith(DATA+'/')]+[COVERAGE,PROOF,COMPAT]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_SCOPED_BWA_MEM2_FAMILY_ADMITTED',totals=result,checksums=len(sums),literature_pages_published=False,whole_goal_complete=False)));return result

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--apply',action='store_true');args=parser.parse_args()
 try:
  if args.apply:require(args.private is not None and args.out is not None,'Retained whole private qualification and NEW receipt required');result=apply(args.root.resolve(),args.private.resolve(),args.out.resolve())
  else:result=check(args.root.resolve())
  print(json.dumps(result,indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete scoped BWA-MEM2 catalog admission; preserve original science/metadata/failures and resolve the named cause: '+str(failure))
