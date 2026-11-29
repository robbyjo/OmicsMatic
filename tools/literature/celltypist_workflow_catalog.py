"""Three original role reviews and one source-qualified CellTypist family."""
import argparse,base64,copy,difflib,html,json,os,re,zipfile
from pathlib import Path
import juicer_workflow_catalog as prior
import celltypist_review_source_audit as source
from catalog_source_integrity import digest,reverse_delta
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from ascat_catalog import checksums,verify_sums
ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/celltypist-workflow-admission';VALIDATION='docs/literature/celltypist-workflow-validation';Q=VALIDATION+'/QUALIFICATION.json'
CLI='src/main/java/org/jlinalg/cli/JLinAlgCli.java';OLD_CLI=VALIDATION+'/JLinAlgCli-before.java.txt'
COMPAT=DATA+'/celltypist-dispatch-shared-source-compatibility.json';COVERAGE=DATA+'/celltypist-workflow-coverage.json';PROOF=DATA+'/celltypist-workflow-validation.json'
CODE=['tools/literature/celltypist_workflow_catalog.py','tools/literature/test_celltypist_workflow_catalog.py','docs/celltypist-tools.md',CLI,OLD_CLI,Q]+['src/main/java/org/jlinalg/cli/CellTypist'+n+'.java'for n in ['Audit','Request','Runtime','ToolsCli']]+['src/main/java/org/jlinalg/singlecell/CellTypistInference.java','src/test/java/org/jlinalg/singlecell/CellTypistInferenceTest.java','src/test/java/org/jlinalg/cli/CellTypistWorkflowTest.java']+['src/main/resources/org/jlinalg/omics/celltypist/'+n for n in ['LOCK.json','SOURCE.json','LICENSE-CellTypist-MIT.txt','bind_runtime.py','workflow.py','SETUP.md','request-example.json']]+source.SOURCE_FILES+[source.FOLDER+'/'+n for n in ['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json','SOURCE-PROFILE.json']]
NOTE='Original unmodified CellTypist1.6.0/1.6.3 CPU custom training, two-pass top-gene feature selection, ordinary/fast annotation, heuristic/supplied over-clustering, majority voting, original dotplots and annotated H5AD. Java independently checks every complete exported query cell, scaler/margin/independent sigmoid, threshold label, majority vote and dotplot statistic. Complete original2000x18950 training and400x18950 query controls remain intact. P008 did not report an edition; P093 reports1.6.0 in popV and P094 reports1.6.3 label transfer. The inspected popV0.2.2 confidence caller stores maximum sigmoid although the paper describes vote purity. Standalone controls explicitly use n_jobs1 rather than that caller n_jobs10/reference subsample. No full popV, native optimizer/Leiden refit, independent H5AD/pixel interpretation, biological accuracy or whole-paper equivalence is certified.'
ACTION='Read docs/celltypist-tools.md, WARNINGS.md, source warnings, input-view.json and process logs. Missing/forbidden exact prerequisites: SKIP3/exit3, dependent analysis skipped; prepare a permitted runtime separately. Invalid, numerical/convergence, integrity, requested-vote or whole-capacity failure: FAIL2/exit2, no complete requested result. Preserve all whole original/failed inputs, models, outputs, runtimes and actual producing JARs/driver classes. Diagnose before NEW output without source patches, cell/gene subsets, ID/NaN repair, silent setting changes or old-identity refresh. Independent sigmoids, vote purity and original truncated Unassigned labels remain distinct. Cell Ranger stays excluded; MaxQuant stays skipped/pending.'
NOTICE='250 frozen papers;453 named labels;492 provider definitions;2743 observations;2048 reviewed uses and695 pending. There are192 scoped families(37native,155upstream) and240 missing labels. This checkpoint adds three source-use reviews and one scoped upstream family, with no separate native-family credit. The full250-paper objective remains active.'

def totals():
 d=prior.totals();d.update(scoped_families=192,upstream=155,missing_labels=240,reviewed_uses=2048,pending_uses=695);return d
def dispatch_bytes(before,after):
 anchor=b'        if (arguments.length > 0 && arguments[0].equals("juicer-tools"))\n            return JuicerToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n'
 added=b'        if (arguments.length > 0 && arguments[0].equals("celltypist-tools"))\n            return CellTypistToolsCli.run(Arrays.copyOfRange(arguments, 1, arguments.length), output, errorOutput);\n';help=b'              java -jar omicsmatic-<version>.jar juicer-tools --help\n'
 require(before.count(anchor)==before.count(help)==1,'Exact original dispatcher anchors differ')
 require(after==before.replace(anchor,anchor+added,1).replace(help,help+b'              java -jar omicsmatic-<version>.jar celltypist-tools --help\n',1),'Only exact literal CellTypist dispatcher/help insertions allowed')
def compatibility(root):
 before=(root/OLD_CLI).read_bytes();after=(root/CLI).read_bytes();dispatch_bytes(before,after);old,new=before.splitlines(keepends=True),after.splitlines(keepends=True);edits=[]
 for op,i,j,a,b in difflib.SequenceMatcher(a=old,b=new,autojunk=False).get_opcodes():
  if op!='equal':
   raw=b''.join(old[i:j]);chunk=b''.join(new[a:b]);require(op=='insert'and not raw,'Scientific source cannot use dispatcher inverse');edits.append(dict(after_start_line=a,after_end_line=b,after_chunk_sha256=digest(chunk),before_bytes=0,before_chunk_sha256=digest(b''),before_gzip_base64=base64.b64encode(bytes.fromhex('1f8b08000000000002ff03000000000000000000')).decode()))
 row=dict(path=CLI,before_bytes=len(before),before_sha256=digest(before),after_sha256=digest(after),edits=edits);require(len(edits)==2 and reverse_delta(after,row)==before,'CellTypist exact dispatcher inverse differs')
 return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_id='celltypist',scope='Only literal CellTypist dispatch/help insertions; no scientific source waiver or prior identity refresh.',paths=[row])
class PriorRoot:
 def __init__(self,root):self.root=root
 def __truediv__(self,name):return self.root/(OLD_CLI if str(name)==CLI else name)
 def resolve(self):return self.root.resolve()
def predecessor(root,before):
 compatibility(root);view=PriorRoot(root);require(prior.check(view)==prior.totals(),'Complete qualified predecessor differs');require(before=={n:(root/n).read_bytes()for n in META},'Concurrent prior metadata change');return read(root/prior.FOLDER/'REGISTRY.json')
def archived_predecessor(root,before):
 # Replay the exact preceding workflow and its complete QC/review predecessor.
 view=PriorRoot(root);compatibility(root);prior.compatibility(view)
 folder=root/prior.FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Prior original workflow baseline changed');require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Prior workflow scientific/source identities changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:older={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in older.items()}==base['metadata'],'Prior archived metadata differs')
 qcview=prior.PriorRoot(view);qcfolder=root/prior.prior.FOLDER;qcbase=read(qcfolder/'BASELINE.json')
 require(pin(qcfolder/'metadata-before.zip')==qcbase['archive']and pin(qcfolder/'PREVIOUS-SHA256SUMS')==qcbase['previous_checksums'],'Prior QC baseline changed');require({n:pin(qcview/n)for n in prior.prior.CODE}==qcbase['sources'],'Prior QC/review sources changed')
 with zipfile.ZipFile(qcfolder/'metadata-before.zip')as z:oldest={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in oldest.items()}==qcbase['metadata'],'Prior QC archived metadata differs')
 registry=prior.prior.predecessor(qcview,oldest);expected,registry,_=prior.prior.transition(qcview,oldest,registry,read(root/prior.prior.Q));require(older==expected and read(qcfolder/'REGISTRY.json')==registry,'Exact complete QC predecessor transition differs')
 expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q));require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact complete original workflow predecessor differs');return registry
def qualification(q):
 require(q['schema_version']==1 and q['status']=='PASS_SCOPED_COMPLETE_CELLTYPIST_CPU_WORKFLOW','Complete CellTypist qualification missing')
 require(q['editions']==['1.6.0','1.6.3']and q['java_tests']==20 and q['source_review_tests']==4 and q['whole_training_shape']==[2000,18950]and q['whole_query_shape']==[400,18950],'Original complete input/test population differs')
 require(q['fitted_model_genes']=={'1.6.0':16201,'1.6.3':1830}and q['classes']==10 and q['primitive_prediction_cases_per_edition']==16 and q['primitive_vote_cases_per_edition']==5,'Original fitted/primitive population differs')
 for field in ['both_packaged_training_workflows_passed','ordinary_and_fast_source_scores_identical','native_scoring_voting_dotplots_complete','native_immutable_Windows_Linux_passed','all_original_inputs_and_source_unchanged','missing_runtime_SKIPPED3','whole_capacity_FAIL2','original_convergence_warning_FAIL2','all_unassigned_source_truncation_preserved_and_warned','supplied_metadata_clusters_passed','tampered_bundle_and_wrong_producer_FAIL2','previous_failed_attempts_retained','all_actual_scientific_JARs_and_driver_classes_retained','no_upstream_source_patches','no_external_cell_or_gene_subsets','no_ID_NaN_or_golden_repairs','no_old_identity_refresh','development_literature_pages_not_published']:
  require(q.get(field)is True,'Missing qualification proof: '+field)
 for field in ['native_optimizer_or_Leiden_refit','whole_popV_or_paper_reproduced','whole_goal_complete']:require(q.get(field)is False,'Unsupported scope/completion claimed: '+field)
def transition(root,before,registry,q):
 qualification(q);papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in [0,1,2,7]];require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Whole predecessor arithmetic differs');registry=copy.deepcopy(registry)
 roles={x['paper_id']:x for x in read(root/source.FOLDER/'ROLES.json')['roles']};reviews=read(root/source.FOLDER/'REVIEW-ENTRIES.json')['reviews'];members=['P008','P093','P094'];require(sorted(roles)==members and len(reviews)==3,'Three complete original role reviews required')
 tool=next(x for x in inventory if x['id']=='celltypist');require(tool['implementation_status']=='missing'and tool['papers']==members,'Exactly one missing three-use CellTypist family required')
 for pid,role in roles.items():
  paper=next(p for p in papers if p['paper_id']==pid);use=next(t for t in paper['tools']if t['tool_id']=='celltypist');review=next(r for r in reviews if r['pmcid']==paper['pmcid']);require(not any(r['pmcid']==paper['pmcid']and r['tool_id']=='celltypist'for r in ledger['reviews']),'A prior review would be overwritten')
  require(review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']and review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note'],'Original source anchor or role semantics differ')
  use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-expanded-primary-source-census')
 ledger['reviews'].extend(reviews);tool.update(current_coverage='upstream-adapter-validated',existing_source='src/main/java/org/jlinalg/cli/CellTypistToolsCli.java',coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source='src/main/java/org/jlinalg/cli/CellTypistToolsCli.java',implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=source.FOLDER+'/ROLES.json',paper_role_qualification=roles,source_review_status='three-primary-role-reviews; original160_163-CPU-workflow-qualified; whole-paper-review-open')
 definition=next(x for x in registry if x['id']=='celltypist');require(definition['current_coverage']=='missing','Prior provider status changed');definition.update(current_coverage='upstream-adapter-validated',existing_source=tool['existing_source'],coverage_note=NOTE)
 summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
 for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
 summary.update(reviewed_tool_uses=2048,pending_tool_use_reviews=695,current_effective_registry=FOLDER+'/REGISTRY.json',celltypist_workflow_qualification=Q);require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole proposed CellTypist accounting differs')
 after=dict(before)
 for i,v in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(v)
 prefix=('# Current CellTypist source reviews and CPU workflow\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../celltypist-tools.md) and [qualification](../celltypist-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.\n\n---\n\n').encode()
 for name in META[3:7]:after[name]=prefix+before[name]
 aside='<aside id="celltypist-workflow-notice"><h2>Original CellTypist CPU workflow</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
 for name in META[8:]:
  page=before[name].decode();require('id="celltypist-workflow-notice"'not in page and'<body>'in page,'Unexpected repeated development report')
  if name==META[8]:
   match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Prior complete embedded report differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
  after[name]=page.replace('<body>','<body>'+aside,1).encode()
 coverage=dict(schema_version=1,tool_id='celltypist',qualification=Q,source_review=source.FOLDER+'/ROLES.json',scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_source_review_credit=3,whole_paper_reproduced=False,whole_goal_complete=False)
 return after,registry,coverage
def proof_record():return dict(schema_version=1,status='SCOPED_ORIGINAL_CELLTYPIST_CPU_WORKFLOW',qualification=Q,guide='docs/celltypist-tools.md',compatibility=COMPAT,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_source_review_credit=3,raw_source_text_published=False,literature_pages_published=False,whole_goal_complete=False)
def check(root):
 folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact CellTypist baseline changed');require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified CellTypist source/profile/guide changed')
 with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole archived metadata population differs');before={n:z.read(n)for n in META}
 require({n:identity(v)for n,v in before.items()}==base['metadata'],'Original archived metadata bytes differ');registry=archived_predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Current catalog is not exact qualified transition')
 require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record()and read(root/COMPAT)==compatibility(root),'Current complete provider/coverage/proof differs');require(read(root/source.FOLDER/'SOURCE-PROFILE.json')==source.source_profile(root),'Primary role source profile changed');verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
 previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes());require(set(sums)==set(previous)|{Path(n).name for n in [COMPAT,COVERAGE,PROOF]},'Complete checksum population differs');changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated retained checksum changed');verify_sums(root,sums);return totals()
def apply(root,private,out,cache):
 require(not(root/FOLDER).exists()and out.is_relative_to(private)and not out.exists(),'NEW admission/private receipt required');source.audit(root,cache);before={n:(root/n).read_bytes()for n in META};registry=predecessor(root,before);after,registry,coverage=transition(root,before,registry,read(root/Q));previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==959,'Complete preceding checksum population differs');verify_sums(root,sums);out.mkdir();folder=root/FOLDER;folder.mkdir()
 with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for n,v in before.items():z.writestr(n,v)
 (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
 (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),prior_reviews_preserved=True)))
 for i,(n,v)in enumerate(after.items()):
  require((root/n).read_bytes()==before[n],'Concurrent catalog mutation');stage=out/('stage-'+str(i));stage.write_bytes(v);os.replace(stage,root/n)
 for n,v in [(FOLDER+'/REGISTRY.json',registry),(COMPAT,compatibility(root)),(COVERAGE,coverage),(PROOF,proof_record())]:(root/n).write_bytes(encoded(v))
 for n in [n for n in META if n.startswith(DATA+'/')]+[COMPAT,COVERAGE,PROOF]:sums[Path(n).name]=pin(root/n)['sha256']
 newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'new-SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS');value=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_CELLTYPIST_FAMILY_THREE_SOURCE_REVIEWS',totals=value,checksums=len(sums),whole_goal_complete=False)));return value
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
 try:
  if a.apply:require(a.private and a.out and a.xml_cache,'Apply needs private evidence, NEW receipt and full XML cache');v=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
  else:v=check(a.root.resolve())
  print(json.dumps(v,indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete CellTypist catalog admission; preserve all old evidence and diagnose in a NEW attempt: '+str(e))
