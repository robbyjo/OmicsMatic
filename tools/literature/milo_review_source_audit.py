# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Replay250 original XMLs; prepare four Milo reviews and one explicit recovery.

No catalog credit, runtime admission or original observation mutation occurs here.
Complete copyrighted primary and caller text stays in the private intake cache.
"""
import argparse,copy,gzip,hashlib,json,re,xml.etree.ElementTree as ET
from pathlib import Path
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort
from milo_review_roles import ROLES
ROOT=Path(__file__).resolve().parents[2]
FOLDER='docs/literature/milo-reviewed-source-audit'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])(?:miloR|Milo)(?![A-Za-z0-9_])',re.I)
FORWARD_PATTERN=r'(?-i:(?<![A-Za-z0-9_])(?:miloR|MiloR|Milo)(?![A-Za-z0-9_]))'
OTHER_STRUCTURES={
 ('P085','body//fig','8c997346e9e29e971078f7bb0edbd3e70b774e5a2ad9b8aa9611cc2aec57a029'):'Extended Data Fig6 identifies Milo neighbourhoods as composition-plot observations after CellTrek mapping; same reviewed regional abundance role.',
 ('P087','back','e4b82e94ae0ead158a62184ce972b83492927be4154f7cac408874b7b687d31e'):'Extended-data captions include Milo T/NK and B/plasma neighbourhood abundance plots; other named Wilcoxon and deconvolution analyses are separate.',
 ('P087','body//fig','e54b57d9eb9a2c40d14d51cb9165250efc52d4c3a85ccbc3e2430aa127eccdbe'):'Fig2 identifies lineage neighbourhood abundance, logFC and FDR0.05; supports the same recovered positive use.',
 ('P100','body//fig','09f5df5a023dc131a8728d1180f0498ae486e441d44b97dbb489d9574e6fbe42'):'Fig2 identifies library-blocked MASL/MASH/CTRL neighbourhood comparisons and FDR0.05; TCR networks are a separate role.'
}
def read(p):return json.loads(Path(p).read_bytes())
def pin(p):
 raw=Path(p).read_bytes();return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
def encoded(x):return(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()
def require(ok,message):
 if not ok:raise ValueError(message)
def reported_version_pattern(edition):
 return re.compile(PATTERN.pattern+r'\s*(?:\(\s*)?(?:v\.?\s*)?'+re.escape(edition)+r'(?![A-Za-z0-9_.])',re.I)
def collect(root,cache):
 papers=read(root/'docs/literature/omics-2023-2026/papers.json');verify_fixed_cohort(root,root/'docs/literature/omics-2023-2026',papers)
 registry=read(root/'docs/literature/juicer-workflow-admission/REGISTRY.json');old=next(x for x in registry if x['id']=='milo');new=copy.deepcopy(old);new['pattern']=FORWARD_PATTERN
 census=dict(schema_version=1,frozen_interval=['2023-10-23','2026-10-23'],pattern=PATTERN.pattern,collector=pin(Path(collector.__file__)),sources={},contexts=[],other_structures=[]);selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16000001)
  require(len(raw)<=16000000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Original full primary XML differs: '+paper['paper_id']);tree=ET.fromstring(raw)
  require(any((n.text or'').strip().lower()==paper['doi'].lower()for n in tree.findall('front/article-meta/article-id')),'Primary DOI differs')
  ps=list(collector.paragraphs(tree));census['sources'][paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256'])
  for item in ps:
   if PATTERN.search(item['match_text']):census['contexts'].append(dict(paper_id=paper['paper_id'],paragraph_index=item['paragraph_index'],section=item['section'],paragraph_sha256=hashlib.sha256(item['text'].encode()).hexdigest()))
  for location in ['front/article-meta/abstract','back','floats-group','body//supplementary-material','body//table-wrap','body//fig']:
   for node in tree.findall(location):
    if PATTERN.search(collector.matching_words(node)):census['other_structures'].append(dict(paper_id=paper['paper_id'],location=location,sha256=hashlib.sha256(ET.tostring(node)).hexdigest()))
  if paper['paper_id']in ROLES:selected[paper['paper_id']]=(paper,ps)
 require(len(census['sources'])==250 and len(census['contexts'])==10 and set(x['paper_id']for x in census['contexts'])==set(ROLES),'Complete named Milo context population differs')
 require({(x['paper_id'],x['location'],x['sha256'])for x in census['other_structures']}==set(OTHER_STRUCTURES),'Additional nonparagraph named structure requires review')
 census['other_structure_reviews']=[dict(paper_id=p,location=l,sha256=h,review=note,new_distinct_tool_membership=False)for(p,l,h),note in OTHER_STRUCTURES.items()]
 roles=[];reviews=[];recovered=[]
 for pid,spec in ROLES.items():
  paper,ps=selected[pid];by={x['paragraph_index']:x for x in ps};observed=[x['paragraph_index']for x in ps if PATTERN.search(x['match_text'])]
  require(observed==spec['paragraphs'],'Incomplete primary contexts: '+pid)
  if spec['reported_version']is not None:require(any(reported_version_pattern(spec['reported_version']).search(by[i]['match_text'])for i in observed),'Primary edition not established: '+pid)
  anchors=[dict(paragraph_index=i,section=by[i]['section'],paragraph_sha256=hashlib.sha256(by[i]['text'].encode()).hexdigest(),matching_text_sha256=hashlib.sha256(by[i]['match_text'].encode()).hexdigest())for i in observed]
  primary=next(x for x in anchors if x['paragraph_index']==spec['primary']);uses=[x for x in paper['tools']if x['tool_id']=='milo'];require(len(uses)==(0 if pid=='P087'else 1),'Original membership population differs')
  if uses:require(uses[0]['evidence_paragraph_index']==spec['primary']and uses[0]['evidence_paragraph_sha256']==primary['paragraph_sha256'],'Original selected anchor differs')
  else:
   require(not re.search(old['pattern'],by[spec['primary']]['match_text'],re.I)and re.search(new['pattern'],by[spec['primary']]['match_text'],re.I),'Recovery must explain the original extractor omission')
   recovered.append(dict(paper_id=pid,pmcid=paper['pmcid'],doi=paper['doi'],tool_id='milo',primary_anchor=primary,original_observation_present=False,proposed_forward_registry_pattern=FORWARD_PATTERN,reason='Reported MiloR spelling missed by frozen case-sensitive miloR/Milo pattern',admitted=False))
  scope=spec['caution']+' This primary review does not admit a runtime, establish an executed author command or reproduce a complete paper.'
  review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='milo',evidence_paragraph_sha256=primary['paragraph_sha256'],use_summary=spec['usage'],implementation_scope_note=scope,supporting_evidence=[{k:a[k]for k in('paragraph_index','paragraph_sha256','section')}for a in anchors if a['paragraph_index']!=spec['primary']])
  collector.validate_supporting_evidence(ps,[review],{'milo':new});reviews.append(review)
  roles.append(dict(paper_id=pid,pmcid=paper['pmcid'],doi=paper['doi'],tool_id='milo',primary_anchors=anchors,original_reported_version=spec['reported_version'],version_statement_audited_against_complete_named_primary_contexts=True,original_extracted_membership=bool(uses),extractor_near_name_version_preserved=uses[0]['version_reported_near_name']if uses else None,use_summary=spec['usage'],implementation_scope_note=scope,reported_operations=spec['operations'],source_review_complete_for_named_contexts=True,paper_wide_completeness_review_open=True,source_audit_admits_runtime=False))
 return census,dict(schema_version=1,roles=roles,source_reviews_ready=4,recovered_observations_ready=1,new_source_review_credit=0,catalog_admission_pending=True,new_family_credit=0,whole_goal_complete=False),dict(schema_version=1,reviews=reviews),dict(schema_version=1,recovered=recovered,proposed_registry_before=old,proposed_registry_after=new,original_observations_changed=False,catalog_admission_pending=True)
SOURCE_FILES=['tools/literature/milo_review_roles.py','tools/literature/milo_review_source_audit.py','tools/literature/test_milo_review_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py']
NAMES=['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json','RECOVERED-OBSERVATION.json']
def source_profile(root):return dict(schema_version=1,status='PRIMARY_MILO_NAMED_ROLE_REVIEW_SOURCE_PROFILE',sources={n:pin(root/n)for n in SOURCE_FILES},original_scientific_identities_refreshed=False,runtime_admitted=False,whole_goal_complete=False)
def audit(root,cache):
 require(read(root/FOLDER/'SOURCE-PROFILE.json')==source_profile(root),'Saved primary-review source profile differs; retain the previous source/profile and use NEW qualification')
 values=collect(root,cache)
 for name,value in zip(NAMES,values):require(read(root/FOLDER/name)==value,'Saved primary Milo review changed: '+name)
 return dict(status='PASS250_PRIMARY_MILO_NAMED_CONTEXT_REVIEW',papers=250,named_contexts=10,paper_memberships=4,source_reviews_ready=4,recovered_observations_ready=1,new_source_review_credit=0,new_family_credit=0,catalog_admission_pending=True,whole_goal_complete=False)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',type=Path,required=True);p.add_argument('--write',action='store_true');p.add_argument('--preview',type=Path);a=p.parse_args()
 try:
  root=a.root.resolve();cache=a.xml_cache.resolve()
  if a.preview:
   require(not a.preview.exists(),'NEW preview required');a.preview.mkdir()
   for name,value in zip(NAMES,collect(root,cache)):
    with(a.preview/name).open('xb')as f:f.write(encoded(value))
   print('PREPARED4_PRIMARY_MILO_REVIEWS_AND1_EXPLICIT_RECOVERY_NO_CREDIT')
  else:
   if a.write:
    values=collect(root,cache);folder=root/FOLDER;folder.mkdir()
    for name,value in zip(NAMES,values):
     with(folder/name).open('xb')as f:f.write(encoded(value))
    with(folder/'SOURCE-PROFILE.json').open('xb')as f:f.write(encoded(source_profile(root)))
   print(json.dumps(audit(root,cache),indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete Milo primary review; preserve original sources and old identities: '+str(e))
