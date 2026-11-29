# SPDX-License-Identifier: GPL-3.0-or-later
"""Review every scDblFinder context in the complete frozen 250-paper corpus.

Source-use review grants no runtime, implementation-family or ledger credit.
No original journal paragraph is published in this audit.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,xml.etree.ElementTree as ET,zipfile
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort
ROOT=Path(__file__).resolve().parents[2]
DATA='docs/literature/omics-2023-2026'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])scDblFinder(?![A-Za-z0-9_])',re.I)
ROLES={
 'P046':dict(paragraphs=[47],primary=47,reported_package_version='1.23.4',
  use_summary='Computed scDblFinder 1.23.4 doublet scores and retained cells with scores below 0.3 as one of the reported oRG single-cell QC criteria.',
  implementation_scope_note='Cell Ranger 9.0.1 count generation and CellBender 0.3.2 ambient-RNA removal precede this stage and remain separate. Gene/mitochondrial criteria, Seurat 5.4.0 normalization/regression and repeated clustering are separate operations. The exact scDblFinder command, library/sample assignments and internal fitting settings remain unreported. Version matching does not establish the author commit, exact runtime or whole-paper reproduction; source review alone does not qualify an execution adapter.'),
 'P049':dict(paragraphs=[34],primary=34,reported_package_version=None,
  use_summary='Used cluster-based scDblFinder doublet identification with an expected 10x rate of 0.8% per 1,000 nuclei, then excluded nuclei with scores above 0.5 alongside other reported RGC QC steps.',
  implementation_scope_note='The initial 351,737-nucleus dataset does not establish a pooled library-rate calculation. The exact package edition, original clusters, sample assignments and complete command remain unreported. R 4.4.1, Seurat 5 and the prior Cell Ranger/CellBender/RPCA processing describe separate software. RGC cluster selection, subsampling and gene/mitochondrial criteria are distinct population choices. A score exactly equal to 0.5 is not above the stated exclusion cutoff. This source-only review grants no runtime or population-change credit.'),
 'P228':dict(paragraphs=[11],primary=11,reported_package_version=None,
  use_summary='Detected and removed cell doublets with the R package scDblFinder before SCTransform normalization and Harmony integration in the reported snRNA-seq workflow.',
  implementation_scope_note='Package edition, cutoff, sample assignments, cluster settings and complete call remain unreported. Cell Ranger count generation, the gene-detection/mitochondrial criteria, Seurat normalization/integration/clustering/marker tests and sccomp composition analysis are separate stages. Do not transfer another paper\'s version or score criterion to this context. Source review alone does not implement those stages or qualify an execution adapter.')
}
def require(ok,message):
 if not ok:raise ValueError(message)
def basis(root,name):
 archive=root/'docs/literature/scdblfinder-workflow-admission/metadata-before.zip'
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
 require(len(sources)==250,'Whole frozen paper population differs')
 require({(x['paper_id'],x['paragraph_index'])for x in contexts}=={(pid,i)for pid,spec in ROLES.items()for i in spec['paragraphs']},'Unreviewed or missing named primary context')
 require({(x['paper_id'],x['location'])for x in other}=={('P049','back')}and len(other)==1,'Additional named nonparagraph structure requires review')
 registry=json.loads((root/'docs/literature/mungesumstats-workflow-admission/REGISTRY.json').read_bytes());definition=next(x for x in registry if x['id']=='scdblfinder');require(definition['current_coverage']=='missing','The original missing definition differs')
 rows=[];reviews=[]
 for pid,spec in ROLES.items():
  paper,ps=selected[pid];anchors=[x for x in contexts if x['paper_id']==pid];primary=next(x for x in anchors if x['paragraph_index']==spec['primary']);use=next(x for x in paper['tools']if x['tool_id']=='scdblfinder')
  require(use['evidence_paragraph_index']==spec['primary']and use['evidence_paragraph_sha256']==primary['paragraph_sha256'],'Existing primary observation differs')
  review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='scdblfinder',evidence_paragraph_sha256=primary['paragraph_sha256'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],supporting_evidence=[])
  collector.validate_supporting_evidence(ps,[review],{'scdblfinder':definition});reviews.append(review)
  rows.append(dict(paper_id=pid,doi=paper['doi'],pmcid=paper['pmcid'],anchors=anchors,reported_package_version=spec['reported_package_version'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],whole_paper_review_open=True))
 ledger=json.loads(basis(root,'tools/literature/reviewed-uses.json'));prior=[x for x in ledger['reviews']if x['tool_id']=='scdblfinder'];require(not prior,'Existing scDblFinder primary review requires explicit reconciliation')
 return dict(schema_version=1,status='PASS250_PRIMARY_XML_THREE_SCDBLFINDER_ROLES',sources=sources,contexts=contexts,other_structures=[dict(x,classification='BIBLIOGRAPHIC_REFERENCE',runtime_credit=0)for x in other],roles=rows,prepared_reviews=reviews,prior_reviews_unchanged=prior,new_primary_reviews_ready=3,expanded_primary_reviews_ready=0,new_family_credit=0,new_review_credit=0,catalog_changed=False,whole_goal_complete=False)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
 try:
  value=collect(a.root.resolve(),a.xml_cache.resolve());a.out.mkdir()
  with(a.out/'SOURCE-REVIEW.json').open('x',encoding='utf-8',newline='\n')as f:json.dump(value,f,ensure_ascii=False,indent=2);f.write('\n')
  print(json.dumps({k:value[k]for k in ['status','new_primary_reviews_ready','new_family_credit','new_review_credit','whole_goal_complete']}))
 except Exception as e:raise SystemExit('FAIL2: preserve the whole original sources and diagnose before a NEW source audit: '+str(e))
