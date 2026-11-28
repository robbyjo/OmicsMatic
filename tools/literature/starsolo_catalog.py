"""Admit one scoped original STARsolo family, preserving frozen source roles and prior evidence."""
import argparse,copy,html,json,os,re,sys,zipfile
from pathlib import Path
import star_source_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/starsolo-workflow-validation';Q=FOLDER+'/QUALIFICATION.json'
COVERAGE=DATA+'/starsolo-workflow-coverage.json';PROOF=DATA+'/starsolo-workflow-validation.json'
CODE=['tools/literature/starsolo_catalog.py','docs/starsolo-tools.md','src/main/java/org/jlinalg/cli/JLinAlgCli.java','src/main/java/org/jlinalg/sequence/StarSoloCounts.java','src/test/java/org/jlinalg/sequence/StarSoloCountsTest.java','src/test/java/org/jlinalg/cli/StarSoloInputAuditTest.java','src/test/java/org/jlinalg/cli/StarSoloRequestTest.java','src/main/resources/org/jlinalg/sequence/starsolo/STAR-LICENSE.txt']+['src/main/java/org/jlinalg/cli/StarSolo'+n+'.java'for n in ('AuxInputs','Bundle','Index','InputAudit','Io','OutputAudit','Request','ToolsCli','Workflow')]
NOTE='Scoped original STAR2.7.11b Linux x86_64 CB_UMI_Simple integration with native Java complete-input, whitelist/VCF, MEX, filtered-value and SAM/BAM audits;9 qualified source profiles, immutable Linux/Windows native verification and genuine whole-input replay. A final source-path preflight-only change received a fresh whole-input run and both host checks; original profile producer identities remain retained. Qualified profiles cover Gene/GeneFull/Velocyto, None/TopCells source calling, source whitelist conversion, directional UMI deduplication, Uniform/EM fractional counts, both embedded-barcode mates, original WASP BAM tagging and all9 reads across two gzip lanes on a FIFO-capable Linux filesystem. Source TopCells rank/tie and invalid-whitelist quirks, nonfinite descriptive QC and absent/failing WASP tags remain prominent. Historical releases, unresolved author settings, full paper pipelines and unqualified parameter combinations remain outside this scope.'
ACTION='Inspect each run\'s WARNINGS.md and complete original input/source/native evidence. Missing/forbidden exact prerequisites are SKIP3: skip the dependent analysis and supply the permitted prerequisite separately. Invalid input, source, integrity, numerical or capacity failures are FAIL2: retain originals and failed evidence, resolve the named cause and use NEW output. Never discard reads, rename identifiers, subset the index/VCF, force cell cardinality, replace NaN/Inf or change expected results to pass. WASP requires original BAM and VCF column10; missing vW is unassessable. Historical paper versions/recipes remain separate gaps.'

def totals():
 value=prior.totals();value.update(scoped_families=187,upstream=150,missing_labels=245);return value

def predecessor(root,before):
 folder=root/prior.FOLDER;base=read(folder/'BASELINE.json')
 require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/prior.Q)==base['qualification'],'Prior STAR source-review evidence differs')
 require({n:pin(root/n)for n in prior.CODE}==base['sources'],'Prior STAR source auditor/rows/bulk implementation changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Prior STAR baseline population differs');older={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Prior STAR baseline bytes differ')
 registry=prior.predecessor(root,older);expected,registry,_=prior.transition(root,older,registry,read(root/prior.Q))
 require(before==expected and read(folder/'REGISTRY.json')==registry,'Complete prior STAR source transition differs');return registry

def qualification(root,q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_STARsolo_NATIVE_AND_SOURCE_WORKFLOW'and q['version']=='2.7.11b','Original STARsolo qualification differs')
 require(q['source_profiles']==9 and q['windows_native_profiles']==9 and q['fresh_replays']==1 and q['public_refusal_controls']==10 and q['expected_SKIP3']==1 and q['expected_FAIL2']==9,'Genuine source/native/replay/refusal population differs')
 require(q['unit_tests']==dict(tests=29,failures=0,errors=0,skipped=0)and q['new_family_credit']==1 and q['new_native_family_credit']==0,'Test/family accounting differs')
 require(q['final_output_path_preflight']['fresh_source_runs']==1 and q['final_output_path_preflight']['native_hosts']==['Linux','Windows']and q['final_output_path_preflight']['explicit_path_refusals']==1 and q['final_output_path_preflight']['scientific_command_and_all_other_workflow_source_unchanged']is True,'Final source-path preflight scope differs')
 require(q['source_topcells_exact_one_expectation_passed']is False and q['original_failed_scientific_and_source_attempts_retained']is True and q['all_parameters_or_historic_releases_qualified']is False and q['whole_paper_reproduced']is False and q['whole_goal_complete']is False,'Unreportable source behavior or scientific scope changed')
 require(all(pin(root/n)==value for n,value in q['compiled_sources'].items()),'Qualified compiled source/resource bytes changed; preserve the exact producer before NEW qualification')

def coverage(papers):
 return dict(schema_version=1,tool_id='starsolo',qualification=Q,roles=[dict(paper_id=p['paper_id'],source_role_qualification=u.get('source_role_qualification',prior.Q),author_recipe_reproduced=False,current_workflow_qualification=Q)for p in papers for u in p['tools']if u['tool_id']=='starsolo'],new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,whole_paper_reproduced=False,whole_goal_complete=False)

def transition(root,before,registry,q):
 qualification(root,q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in (0,1,2,7)]
 require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Complete predecessor arithmetic differs')
 inventory,summary,registry=map(copy.deepcopy,(inventory,summary,registry));target=next(t for t in inventory if t['id']=='starsolo');require(target['implementation_status']=='missing'and target['paper_count']==8 and target['source_roles_reviewed']==8,'Exactly one missing source-reviewed STARsolo family required')
 target.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/StarSoloToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/StarSoloToolsCli.java',implementation_scope=NOTE,validation_note='29 unit tests;9 actual complete source profiles and9 immutable Windows native checks;1 genuine fresh replay;10 expected public refusals. Original source/runtime failures and the failed exact-one TopCells expectation remain retained. No whole-paper or historical-release credit.',workflow_qualification=Q)
 definition=next(t for t in registry if t['id']=='starsolo');require(definition['current_coverage']=='missing','Prior provider coverage differs');definition.update(current_coverage=target['current_coverage'],existing_source=target['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 summary['integration_family_counts'].update(scoped=187,upstream=150,including_existing_adapters=188)
 summary.update(current_effective_registry=FOLDER+'/REGISTRY.json',starsolo_workflow_qualification=Q)
 require(validate(papers,inventory,summary,ledger,registry)==totals(),'Proposed whole-catalog arithmetic differs')
 old_inventory={t['id']:t for t in json.loads(before[META[1]])};require(all(t==old_inventory[t['id']]for t in inventory if t['id']!='starsolo'),'Unrelated tool inventory changed')
 require(len(coverage(papers)['roles'])==8,'Complete current source-role population differs');after=dict(before)
 for i,value in ((1,inventory),(2,summary)):after[META[i]]=encoded(value)
 notice='250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;187 scoped families(37native,150upstream);245missing labels. This admission adds one scoped original STARsolo family and zero paper/source-review credit.'
 preface=('# Current scoped STARsolo workflow\n\n'+notice+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [qualification](../starsolo-workflow-validation/QUALIFICATION.json) and [workflow guide](../../starsolo-tools.md). Earlier checkpoint sections below are historical, including their then-missing STARsolo status; use the current JSON, registry and workflow qualification for present coverage.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=preface+before[name]
 aside='<aside id="starsolo-workflow-notice"><h2>Scoped original STARsolo workflow</h2><p>'+html.escape(notice)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="starsolo-workflow-notice"'not in page and'<body>'in page,'Unexpected/repeated report structure')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
   require(match and json.loads(match[2])==dict(papers=papers,tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior complete embedded report differs')
   payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 require(after[META[0]]==before[META[0]]and after[META[7]]==before[META[7]],'Any frozen paper/source review bytes changed');return after,registry

def proof_record():return dict(schema_version=1,status='PASS_ONE_SCOPED_STARsolo_FAMILY_CATALOG_ADMISSION',totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=0,original_full_paper_analyses_reexecuted=False,literature_pages_published=False,whole_goal_complete=False)

def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums']and pin(root/Q)==base['qualification'],'Scoped STARsolo baseline/qualification differs')
 require({n:pin(root/n)for n in CODE}==base['sources'],'Frozen scoped workflow or catalog transformer changed; use the exact retained matching entrypoint')
 with zipfile.ZipFile(folder/'metadata-before.zip')as archive:
  require(set(archive.namelist())==set(META),'Whole predecessor metadata population differs');before={n:archive.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Exact prior source catalog bytes differ')
 registry=predecessor(root,before);after,registry=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Saved complete scoped catalog differs')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage(json.loads(after[META[0]]))and read(root/PROOF)==proof_record(),'Saved effective registry/coverage/proof differs')
 require(validate(*[json.loads(after[META[i]])for i in (0,1,2,7)],registry)==totals(),'Saved complete arithmetic differs');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 old=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());current=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(current)==set(old)|{Path(COVERAGE).name,Path(PROOF).name},'Complete checksum population differs')
 allowed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(current[n]==v or n in allowed for n,v in old.items()),'Unrelated retained checksum changed');verify_sums(root,current);return totals()

def apply(root,private,out):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW owned catalog/evidence paths required');prior.check(root)
 q=read(private/'starsolo-final-qualification-1/QUALIFICATION.json');before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry=transition(root,before,registry,q)
 previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==941,'Expected whole941-entry predecessor checksums');verify_sums(root,sums)
 out.mkdir();folder=root/FOLDER;folder.mkdir();(root/Q).write_bytes(encoded(q))
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as archive:
  for n,v in before.items():archive.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},qualification=pin(root/Q),sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals())))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent metadata edit; preserve it: '+n)
  if v!=before[n]:stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 (folder/'REGISTRY.json').write_bytes(encoded(registry));(root/COVERAGE).write_bytes(encoded(coverage(json.loads(after[META[0]]))));(root/PROOF).write_bytes(encoded(proof_record()))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS')
 result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_SCOPED_STARsolo_FAMILY_ADMITTED',totals=result,checksums=len(sums),literature_pages_published=False,whole_goal_complete=False)));return result

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--apply',action='store_true');args=parser.parse_args()
 try:
  if args.apply:require(args.private is not None and args.out is not None,'Retained complete private qualification and NEW evidence output required');result=apply(args.root.resolve(),args.private.resolve(),args.out.resolve())
  else:result=check(args.root.resolve())
  print(json.dumps(result,indent=2))
 except Exception as failure:raise SystemExit('FAIL2: no complete scoped STARsolo catalog admission; retain exact source, whole prior metadata and failed evidence, and resolve the named cause: '+str(failure))
