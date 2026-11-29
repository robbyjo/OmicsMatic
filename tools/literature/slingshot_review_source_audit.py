# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Replay250 original XMLs: seven roles, one recovered use, one angular false hit.

This source-review snapshot admits no runtime or catalog credit. After later
admission, its original metadata basis is replayed from the retained baseline.
"""
import argparse,copy,gzip,hashlib,json,re,xml.etree.ElementTree as ET,zipfile
from pathlib import Path
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort
from slingshot_review_roles import ROLES,BACKGROUND,NOT_SOFTWARE,PROPOSED_AZIMUTH_PATTERN
ROOT=Path(__file__).resolve().parents[2];DATA='docs/literature/omics-2023-2026';FOLDER='docs/literature/slingshot-reviewed-source-audit';ADMISSION='docs/literature/slingshot-workflow-admission'
PATTERNS={t:re.compile(r'(?<![A-Za-z0-9_])'+name+r'(?![A-Za-z0-9_])',re.I)for t,name in [('slingshot','Slingshot'),('azimuth','Azimuth')]}
OTHER={('slingshot','P165','body//fig','0cf3c136734dcea39c7076f9b76e93d9637908a144c1ed8203b0125f678fb9d8'):'Figure3h shows Slingshot topology over UMAP; fit representation and a complete command are not established.',('azimuth','P018','body//fig','a61ff892de62933a7ada9da7d98b5758d49563bc486b3bc9f2b5fc5a6d338d36'):'Visual-field angular coordinates, not the reference-mapping software.'}
def read(p):return json.loads(Path(p).read_bytes())
def identity(raw):return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
def pin(p):return identity(Path(p).read_bytes())
def encoded(x):return(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()
def require(ok,message):
 if not ok:raise ValueError(message)
def basis(root,name=DATA+'/papers.json'):
 path=root/ADMISSION/'metadata-before.zip'
 if path.exists():
  base=read(root/ADMISSION/'BASELINE.json');require(pin(path)==base['archive'],'Original source-review metadata archive differs')
  with zipfile.ZipFile(path)as z:raw=z.read(name)
  require(identity(raw)==base['metadata'][name],'Original source-review metadata bytes differ');return raw
 return(root/name).read_bytes()
def version_pattern(edition):return re.compile(PATTERNS['slingshot'].pattern+r'\s*(?:\(\s*)?(?:v\.?\s*)?'+re.escape(edition)+r'(?![A-Za-z0-9_.])',re.I)
def collect(root,cache):
 raw_metadata=basis(root);papers=json.loads(raw_metadata);raw_ledger=basis(root,'tools/literature/reviewed-uses.json');ledger=json.loads(raw_ledger)
 verify_fixed_cohort(root,root/DATA,papers)
 registry=read(root/'docs/literature/milo-workflow-admission/REGISTRY.json');definitions={t:copy.deepcopy(next(x for x in registry if x['id']==t))for t in PATTERNS};forward=copy.deepcopy(definitions);forward['azimuth']['pattern']=PROPOSED_AZIMUTH_PATTERN
 require(not any(x['tool_id']in PATTERNS for x in ledger['reviews']),'An existing primary review needs explicit preservation/supersession')
 census=dict(schema_version=1,metadata_basis=identity(raw_metadata),review_ledger_basis=identity(raw_ledger),patterns={k:p.pattern for k,p in PATTERNS.items()},collector=pin(Path(collector.__file__)),sources={},contexts=[],other_structures=[]);selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16000001)
  require(len(raw)<=16000000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Original full primary XML differs: '+paper['paper_id']);tree=ET.fromstring(raw)
  require(any((x.text or'').strip().lower()==paper['doi'].lower()for x in tree.findall('front/article-meta/article-id')),'Primary DOI differs')
  ps=list(collector.paragraphs(tree));census['sources'][paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256']);selected[paper['paper_id']]=(paper,ps)
  for para in ps:
   for tool,pattern in PATTERNS.items():
    if pattern.search(para['match_text']):census['contexts'].append(dict(tool_id=tool,paper_id=paper['paper_id'],paragraph_index=para['paragraph_index'],section=para['section'],paragraph_sha256=hashlib.sha256(para['text'].encode()).hexdigest()))
  for location in ['front/article-meta/abstract','back','floats-group','body//supplementary-material','body//table-wrap','body//fig']:
   for node in tree.findall(location):
    for tool,pattern in PATTERNS.items():
     if pattern.search(collector.matching_words(node)):census['other_structures'].append(dict(tool_id=tool,paper_id=paper['paper_id'],location=location,sha256=hashlib.sha256(ET.tostring(node)).hexdigest()))
 require(len(census['sources'])==250 and len(census['contexts'])==13,'Complete primary named-context population differs')
 require({(x['tool_id'],x['paper_id'],x['location'],x['sha256'])for x in census['other_structures']}==set(OTHER),'Additional named nonparagraph structure requires review')
 census['other_structure_reviews']=[dict(tool_id=t,paper_id=p,location=l,sha256=h,review=note)for(t,p,l,h),note in OTHER.items()]
 rows=[];reviews=[];recovered=[];retired=[];classified=set()
 for tool,members in ROLES.items():
  for pid,spec in members.items():
   paper,ps=selected[pid];by={x['paragraph_index']:x for x in ps};observed=[x['paragraph_index']for x in ps if PATTERNS[tool].search(x['match_text'])];require(observed==spec['paragraphs'],'Incomplete positive named contexts: '+tool+'/'+pid)
   classified.update((tool,pid,i)for i in observed)
   if spec['reported_version']is not None:require(any(version_pattern(spec['reported_version']).search(by[i]['match_text'])for i in observed),'Reported edition not established by full primary context')
   anchors=[dict(paragraph_index=i,section=by[i]['section'],paragraph_sha256=hashlib.sha256(by[i]['text'].encode()).hexdigest())for i in observed];primary=next(x for x in anchors if x['paragraph_index']==spec['primary'])
   uses=[x for x in paper['tools']if x['tool_id']==tool];is_new=tool=='slingshot'and pid=='P165';require(len(uses)==(0 if is_new else 1),'Original positive membership differs')
   if uses:require(uses[0]['evidence_paragraph_index']==spec['primary']and uses[0]['evidence_paragraph_sha256']==primary['paragraph_sha256'],'Original selected anchor differs')
   else:recovered.append(dict(tool_id=tool,paper_id=pid,pmcid=paper['pmcid'],doi=paper['doi'],primary_anchor=primary,reason='Positive Results use omitted by original Methods-oriented extraction.',admitted=False))
   scope=spec['caution']+' This primary review does not admit a runtime, establish a complete author execution or reproduce a paper.'
   review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id=tool,evidence_paragraph_sha256=primary['paragraph_sha256'],use_summary=spec['usage'],implementation_scope_note=scope,supporting_evidence=[x for x in anchors if x['paragraph_index']!=spec['primary']]);collector.validate_supporting_evidence(ps,[review],forward);reviews.append(review)
   rows.append(dict(tool_id=tool,paper_id=pid,pmcid=paper['pmcid'],doi=paper['doi'],primary_anchors=anchors,original_reported_version=spec['reported_version'],original_extracted_membership=bool(uses),use_summary=spec['usage'],implementation_scope_note=scope,reported_operations=spec['operations'],paper_wide_completeness_review_open=True,source_audit_admits_runtime=False))
 for kind,mapping in [('BACKGROUND_ONLY',BACKGROUND),('NOT_SOFTWARE',NOT_SOFTWARE)]:
  for tool,members in mapping.items():
   for pid,indices in members.items():
    paper,ps=selected[pid];by={x['paragraph_index']:x for x in ps};require([x['paragraph_index']for x in ps if PATTERNS[tool].search(x['match_text'])]==indices,'Incomplete nonpositive context classification');classified.update((tool,pid,i)for i in indices)
    if kind=='NOT_SOFTWARE':
     require((tool,pid,indices)==('azimuth','P018',[108]),'Unknown negative requires explicit semantic review');use=next(x for x in paper['tools']if x['tool_id']==tool);para=by[108]
     require(use['evidence_paragraph_index']==108 and use['evidence_paragraph_sha256']==hashlib.sha256(para['text'].encode()).hexdigest(),'Original angular observation identity differs')
     require('azimuth'in para['match_text']and'elevation'in para['match_text']and'visual'in para['match_text']and not re.search(PROPOSED_AZIMUTH_PATTERN,para['match_text'],re.I),'Negative is not the established lowercase angular context')
     retired.append(dict(tool_id=tool,paper_id=pid,pmcid=paper['pmcid'],doi=paper['doi'],classification='ANGULAR_COORDINATE_NOT_SOFTWARE',original_observation=copy.deepcopy(use),reason='Azimuth describes monitor/visual-field angle during retinotopic imaging, not reference mapping or cell annotation.',review_credit=0,catalog_retraction_pending=True))
    else:require(not any(x['tool_id']==tool for x in paper['tools']),'Background unexpectedly has an original observation')
 require(classified=={(x['tool_id'],x['paper_id'],x['paragraph_index'])for x in census['contexts']},'An original named context has no semantic classification')
 require(len(rows)==len(reviews)==7 and len(recovered)==len(retired)==1,'Review/correction population differs')
 return census,dict(schema_version=1,roles=rows,positive_reviews_ready=7,slingshot_reviews_ready=4,azimuth_reviews_ready=3,new_source_review_credit=0,new_family_credit=0,catalog_admission_pending=True,whole_goal_complete=False),dict(schema_version=1,reviews=reviews),dict(schema_version=1,recovered=recovered,retired=retired,original_registry_definitions=definitions,proposed_azimuth_definition=forward['azimuth'],case_rule_scope='Current frozen corpus only; all case-insensitive occurrences remain in the independent source census, including background and angular uses.',catalog_changes_performed=False,new_family_credit=0,whole_goal_complete=False)
NAMES=['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json','CORRECTIONS.json']
SOURCE_FILES=['tools/literature/slingshot_review_roles.py','tools/literature/slingshot_review_source_audit.py','tools/literature/test_slingshot_review_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py']
def source_profile(root):return dict(schema_version=1,status='PRIMARY_SLINGSHOT_AND_AZIMUTH_DISAMBIGUATION_SOURCE_PROFILE',sources={n:pin(root/n)for n in SOURCE_FILES},old_scientific_identities_refreshed=False,runtime_admitted=False,whole_goal_complete=False)
def audit(root,cache):
 require(read(root/FOLDER/'SOURCE-PROFILE.json')==source_profile(root),'Saved primary-review source profile differs; preserve it and create a NEW qualification')
 for name,value in zip(NAMES,collect(root,cache)):require(read(root/FOLDER/name)==value,'Saved original source review differs: '+name)
 return dict(status='PASS250_PRIMARY_XML_SEVEN_ROLES_ONE_RECOVERY_ONE_ANGULAR_RETRACTION_READY',papers=250,named_contexts=13,source_reviews_ready=7,recovered_observations_ready=1,false_positive_retractions_ready=1,new_review_credit=0,new_family_credit=0,catalog_admission_pending=True,whole_goal_complete=False)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',type=Path,required=True);p.add_argument('--preview',type=Path);p.add_argument('--write',action='store_true');a=p.parse_args()
 try:
  root=a.root.resolve();cache=a.xml_cache.resolve()
  if a.preview:
   require(not a.preview.exists(),'NEW preview required');a.preview.mkdir()
   for name,value in zip(NAMES,collect(root,cache)):(a.preview/name).open('xb').write(encoded(value))
   print('PREPARED_SEVEN_SOURCE_REVIEWS_AND_TWO_EXPLICIT_CORRECTIONS_NO_CREDIT')
  else:
   if a.write:
    values=collect(root,cache);folder=root/FOLDER;folder.mkdir()
    for name,value in zip(NAMES,values):(folder/name).open('xb').write(encoded(value))
    (folder/'SOURCE-PROFILE.json').open('xb').write(encoded(source_profile(root)))
   print(json.dumps(audit(root,cache),indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete source review; preserve original XML/metadata and failed evidence: '+str(e))
