# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay the complete frozen primary corpus for MungeSumstats roles.

This audit assigns no implementation or review-ledger credit. Existing primary
reviews remain intact; P019's second context is recorded as an expansion and
P189's individual review is prepared for a later explicit catalog transition.
No original journal paragraph is written to the public audit.
"""
from pathlib import Path
import argparse, gzip, hashlib, json, re, xml.etree.ElementTree as ET, zipfile
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort

ROOT=Path(__file__).resolve().parents[2]
DATA='docs/literature/omics-2023-2026'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])MungeSumstats(?![A-Za-z0-9_])',re.I)
ROLES={
 'P019':dict(paragraphs=[45,47],primary=47,
  use_summary='Standardized GWAS summary-statistic format and updated SNP cluster identifiers before summary TWAS; separately lifted prepared summaries to GRCh37 for FUMA/MAGMA.',
  implementation_scope_note='The paper does not establish a MungeSumstats edition, dbSNP release, complete formatting arguments or chain release. The effective-sample-size formula, summary imputation, S-PrediXcan, FUMA/MAGMA and novelty/enrichment tests are separate stages. Original source-dependent QC and liftover require their own runtime qualification; a coordinate mapper or numerical component alone does not implement the package.'),
 'P120':dict(paragraphs=[24],primary=24,
  use_summary='Used MungeSumstats to harmonize genome builds between cohort GWAS summary statistics in thyroid-trait meta-analyses.',
  implementation_scope_note='Direction, chain, reference release, package edition and exact arguments remain unreported in the named context. Cohort QC, inverse-variance METAL pooling and LDSC-intercept standard-error adjustment are separate operations.'),
 'P189':dict(paragraphs=[9],primary=9,
  use_summary='Processed proteomic-study genetic associations with MungeSumstats using GRCh37 coordinates before selecting instruments for Mendelian randomization.',
  implementation_scope_note='This context establishes processing in Build37, not a specific liftover direction, reference release, package edition or full QC command. Protein-to-UniProt mapping, significance and MHC selection, LD clumping, instrument-strength thresholds and cis/trans classification are separate stages. No author dataset is filtered or changed by this source audit.')
}

def require(ok,message):
 if not ok:raise ValueError(message)
def pin(p):
 with p.open('rb')as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
def basis(root,name):
 archive=root/'docs/literature/mungesumstats-workflow-admission/metadata-before.zip'
 if archive.exists():
  with zipfile.ZipFile(archive)as z:return z.read(name)
 return(root/name).read_bytes()
def collect(root,cache):
 papers=json.loads(basis(root,DATA+'/papers.json'));verify_fixed_cohort(root,root/DATA,papers)
 sources={};contexts=[];other=[];selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16_000_001)
  require(len(raw)<=16_000_000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Original whole XML differs: '+paper['paper_id'])
  tree=ET.fromstring(raw);require(any((x.text or'').strip().lower()==paper['doi'].lower()for x in tree.findall('front/article-meta/article-id')),'Primary DOI differs')
  ps=list(collector.paragraphs(tree));selected[paper['paper_id']]=(paper,ps)
  sources[paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256'])
  for p in ps:
   if PATTERN.search(p['match_text']):contexts.append(dict(paper_id=paper['paper_id'],paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=hashlib.sha256(p['text'].encode()).hexdigest()))
  for location in ['front/article-meta/abstract','back','floats-group','body//supplementary-material','body//table-wrap','body//fig']:
   for node in tree.findall(location):
    if PATTERN.search(collector.matching_words(node)):other.append(dict(paper_id=paper['paper_id'],location=location,sha256=hashlib.sha256(ET.tostring(node)).hexdigest()))
 require(len(sources)==250,'Whole frozen population differs')
 require({(x['paper_id'],x['paragraph_index'])for x in contexts}=={(pid,i)for pid,spec in ROLES.items()for i in spec['paragraphs']},'Unreviewed or missing named primary context')
 require({(x['paper_id'],x['location'])for x in other}=={(pid,'back')for pid in ROLES}and len(other)==3,'Additional named nonparagraph structure requires individual review')
 registry=json.loads((root/'docs/literature/slingshot-workflow-admission/REGISTRY.json').read_bytes());definition=next(x for x in registry if x['id']=='mungesumstats')
 require(definition['current_coverage']=='missing','This source-only audit must not silently grant runtime credit')
 rows=[];reviews=[]
 for pid,spec in ROLES.items():
  paper,ps=selected[pid];anchors=[x for x in contexts if x['paper_id']==pid];primary=next(x for x in anchors if x['paragraph_index']==spec['primary']);use=next(x for x in paper['tools']if x['tool_id']=='mungesumstats')
  require(use['evidence_paragraph_index']==spec['primary']and use['evidence_paragraph_sha256']==primary['paragraph_sha256'],'Existing selected observation differs')
  additional=[{k:x[k]for k in ['paragraph_index','section','paragraph_sha256']}for x in anchors if x['paragraph_index']!=spec['primary']]
  review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='mungesumstats',evidence_paragraph_sha256=primary['paragraph_sha256'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],supporting_evidence=additional)
  collector.validate_supporting_evidence(ps,[review],{'mungesumstats':definition})
  reviews.append(review);rows.append(dict(paper_id=pid,doi=paper['doi'],pmcid=paper['pmcid'],anchors=anchors,reported_package_version=None,reported_dbSNP_version=None,reported_chain_release=None,use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],whole_paper_review_open=True))
 ledger=json.loads(basis(root,'tools/literature/reviewed-uses.json'));prior=[x for x in ledger['reviews']if x['tool_id']=='mungesumstats']
 require({x['pmcid']for x in prior}=={selected[pid][0]['pmcid']for pid in ['P019','P120']},'Existing primary-review population differs; retain/reconcile explicitly')
 return dict(schema_version=1,status='PASS250_PRIMARY_XML_FOUR_NAMED_CONTEXTS_THREE_DISTINCT_ROLES',sources=sources,contexts=contexts,other_structures=[dict(x,classification='BIBLIOGRAPHIC_REFERENCE_OR_WEB_RESOURCE',runtime_credit=0)for x in other],roles=rows,prepared_reviews=reviews,prior_reviews_unchanged=prior,new_primary_reviews_ready=1,expanded_primary_reviews_ready=1,new_family_credit=0,new_review_credit=0,catalog_changed=False,whole_goal_complete=False)

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
 try:
  value=collect(a.root.resolve(),a.xml_cache.resolve());a.out.mkdir()
  with(a.out/'SOURCE-REVIEW.json').open('x',encoding='utf-8',newline='\n')as f:json.dump(value,f,ensure_ascii=False,indent=2);f.write('\n')
  print(json.dumps({k:value[k]for k in ['status','new_primary_reviews_ready','expanded_primary_reviews_ready','new_family_credit','new_review_credit','whole_goal_complete']}))
 except Exception as e:raise SystemExit('FAIL2: preserve original sources and diagnose before a NEW source audit: '+str(e))
