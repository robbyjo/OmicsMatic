# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Replay all250 original primary XMLs and every named Juicer context.

This prepares four semantic reviews; it does not alter catalog credit or admit
any runtime. Complete original text remains in the private XML/intake cache.
"""
import argparse,gzip,hashlib,json,re,xml.etree.ElementTree as ET
from pathlib import Path
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort
from juicer_review_roles import ROLES
ROOT=Path(__file__).resolve().parents[2]
FOLDER='docs/literature/juicer-reviewed-source-audit'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])Juicer(?![A-Za-z0-9_])',re.I)
def read(p):return json.loads(Path(p).read_bytes())
def pin(p):
 raw=Path(p).read_bytes();return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
def encoded(x):return(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()
def require(ok,message):
 if not ok:raise ValueError(message)
def reported_version_pattern(edition):
 return re.compile(PATTERN.pattern+r'\s*\(\s*v\.?\s*'+re.escape(edition)+r'(?![A-Za-z0-9_.])',re.I)

def collect(root,cache):
 papers=read(root/'docs/literature/omics-2023-2026/papers.json');verify_fixed_cohort(root,root/'docs/literature/omics-2023-2026',papers)
 registry=read(root/'docs/literature/hicpro-workflow-admission/REGISTRY.json');definition=next(x for x in registry if x['id']=='juicer');census=dict(schema_version=1,frozen_interval=['2023-10-23','2026-10-23'],pattern=PATTERN.pattern,collector=pin(Path(collector.__file__)),sources={},contexts=[],other_structures=[]);selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16000001)
  require(len(raw)<=16000000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Original full primary XML differs: '+paper['paper_id']);tree=ET.fromstring(raw)
  require(any((n.text or'').strip().lower()==paper['doi'].lower()for n in tree.findall('front/article-meta/article-id')),'Primary DOI differs')
  ps=list(collector.paragraphs(tree));census['sources'][paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256'])
  for item in ps:
   if PATTERN.search(item['match_text']):census['contexts'].append(dict(paper_id=paper['paper_id'],paragraph_index=item['paragraph_index'],section=item['section'],paragraph_sha256=hashlib.sha256(item['text'].encode()).hexdigest()))
  for location in ['front/article-meta/abstract','back','floats-group','body//supplementary-material']:
   for node in tree.findall(location):
    if PATTERN.search(collector.matching_words(node)):census['other_structures'].append(dict(paper_id=paper['paper_id'],location=location,sha256=hashlib.sha256(ET.tostring(node)).hexdigest()))
  if paper['paper_id']in ROLES:selected[paper['paper_id']]=(paper,ps)
 require(len(census['sources'])==250 and len(census['contexts'])==8 and set(x['paper_id']for x in census['contexts'])==set(ROLES),'Whole named Juicer context population differs')
 require(len(census['other_structures'])==2 and all(x['location']=='back'for x in census['other_structures']) and {x['paper_id']for x in census['other_structures']}=={'P122','P169'},'Additional nonbibliographic Juicer structures need review')
 roles=[];reviews=[]
 for pid,spec in ROLES.items():
  paper,ps=selected[pid];by={x['paragraph_index']:x for x in ps};use=next(x for x in paper['tools']if x['tool_id']=='juicer');observed=[x['paragraph_index']for x in ps if PATTERN.search(x['match_text'])]
  require(observed==spec['paragraphs'],'Incomplete named primary contexts: '+pid)
  if spec['reported_version'] is not None:
   version=reported_version_pattern(spec['reported_version'])
   require(any(version.search(by[i]['match_text'])for i in observed),'Full primary source does not establish the reported edition: '+pid)
  if spec.get('tools_version') is not None:
   tools_version=re.compile(PATTERN.pattern+r'\s+Tools\s*\(\s*v\.?\s*'+re.escape(spec['tools_version'])+r'(?![A-Za-z0-9_.])',re.I)
   require(all(tools_version.search(by[i]['match_text'])for i in spec['tools_version_paragraphs']),'Separate reported Juicer Tools edition changed: '+pid)
  anchors=[dict(paragraph_index=i,section=by[i]['section'],paragraph_sha256=hashlib.sha256(by[i]['text'].encode()).hexdigest(),matching_text_sha256=hashlib.sha256(by[i]['match_text'].encode()).hexdigest())for i in observed]
  primary=next(x for x in anchors if x['paragraph_index']==use['evidence_paragraph_index']);require(primary['paragraph_sha256']==use['evidence_paragraph_sha256'],'Original selected source anchor changed')
  scope=spec['caution']+' This review does not admit a runtime, establish an executed author command or reproduce a complete paper.'
  supporting=[{k:a[k]for k in('paragraph_index','paragraph_sha256','section')}for a in anchors if a['paragraph_index']!=use['evidence_paragraph_index']]
  review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='juicer',evidence_paragraph_sha256=use['evidence_paragraph_sha256'],use_summary=spec['usage'],implementation_scope_note=scope,supporting_evidence=supporting)
  collector.validate_supporting_evidence(ps,[review],{'juicer':definition});reviews.append(review)
  roles.append(dict(paper_id=pid,pmcid=paper['pmcid'],doi=paper['doi'],tool_id='juicer',primary_anchors=anchors,original_reported_version=spec['reported_version'],separate_reported_juicer_tools_version=spec.get('tools_version'),version_statement_audited_against_complete_named_primary_contexts=True,version_reported_explicitly=spec['reported_version']is not None,standalone_runtime_equivalence_to_author_workflow_claimed=False,extractor_near_name_version_preserved=use['version_reported_near_name'],use_summary=spec['usage'],implementation_scope_note=scope,reported_operations=spec['operations'],separate_preparation_and_downstream_steps=spec['separate'],source_review_complete_for_named_contexts=True,paper_wide_completeness_review_open=True,source_audit_admits_runtime=False))
 return census,dict(schema_version=1,roles=roles,source_reviews_ready=4,new_source_review_credit=0,catalog_admission_pending=True,new_family_credit=0,source_audit_admits_runtime=False,whole_goal_complete=False),dict(schema_version=1,reviews=reviews)
SOURCE_FILES=['tools/literature/juicer_review_roles.py','tools/literature/juicer_review_source_audit.py','tools/literature/test_juicer_review_source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py']
def source_profile(root):return dict(schema_version=1,status='PRIMARY_Juicer_NAMED_ROLE_REVIEW_SOURCE_PROFILE',sources={n:pin(root/n)for n in SOURCE_FILES},original_scientific_identities_refreshed=False,runtime_admitted=False,whole_goal_complete=False)
def audit(root,cache):
 require(read(root/FOLDER/'SOURCE-PROFILE.json')==source_profile(root),'Saved primary-review source profile differs; retain the original source/profile and use NEW qualification')
 values=collect(root,cache)
 for name,value in zip(['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json'],values):require(read(root/FOLDER/name)==value,'Saved primary Juicer review changed: '+name)
 return dict(status='PASS250_PRIMARY_Juicer_NAMED_CONTEXT_REVIEW',papers=250,named_contexts=8,paper_memberships=4,source_reviews_ready=4,new_source_review_credit=0,catalog_admission_pending=True,new_family_credit=0,source_audit_admits_runtime=False,whole_goal_complete=False)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',type=Path,required=True);p.add_argument('--write',action='store_true');p.add_argument('--preview',type=Path);a=p.parse_args()
 try:
  root=a.root.resolve();cache=a.xml_cache.resolve()
  if a.preview:
   require(not a.preview.exists(),'NEW private preview required');a.preview.mkdir()
   for name,value in zip(['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json'],collect(root,cache)):
    with(a.preview/name).open('xb')as f:f.write(encoded(value))
   print('PREPARED4_COMPLETE_PRIMARY_Juicer_REVIEWS_CATALOG_AND_RUNTIME_PENDING')
  else:
   if a.write:
    values=collect(root,cache);folder=root/FOLDER;folder.mkdir()
    for name,value in zip(['CENSUS.json','ROLES.json','REVIEW-ENTRIES.json'],values):
     with(folder/name).open('xb')as f:f.write(encoded(value))
    with(folder/'SOURCE-PROFILE.json').open('xb')as f:f.write(encoded(source_profile(root)))
   print(json.dumps(audit(root,cache),indent=2))
 except Exception as e:raise SystemExit('FAIL2: no complete primary Juicer review; retain every original source and failed attempt, and resolve the named cause without changing expected source identities: '+str(e))
