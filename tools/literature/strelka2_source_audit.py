# SPDX-License-Identifier: GPL-3.0-or-later
"""Whole250-source census; preserve three paper uses and the two distinct P132 roles."""
from pathlib import Path
import argparse,gzip,hashlib,json,re,xml.etree.ElementTree as ET,zipfile
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort
ROOT=Path(__file__).resolve().parents[2];DATA='docs/literature/omics-2023-2026'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])Strelka(?:[ -]?2)?(?![A-Za-z0-9_])',re.I)
ROLES={
 'P042':dict(primary=41,support=[],reported_edition='2.9.10',
  use_summary='Called somatic SNVs and short indels with Strelka2 2.9.10 and Mutect2 in the CancerVision matched tumour/normal workflow after CRAM preparation. Reported high-confidence criteria include tumour alternate reads at least2, normal alternate reads at most1, mapping quality at least15, tumour VAF at most5% and population AF at most1% in the panel of normals.',
  implementation_scope_note='Preserve the literal tumour VAF<=5% bound; the MQ summary, population-AF estimator, caller reconciliation and full command are unreported. The prior reviewed use remains unchanged. Supplied-metric masks and a separately validated Strelka2 workflow do not reproduce CancerVision, preprocessing or the complete paper.'),
 'P132':dict(primary=42,support=[44],reported_edition='2.9.10',
  use_summary='Ran Strelka2 2.9.10 on CPLD gene regions using one CRAM as a shared normal for all other samples. Applied depth>10, PASS, inclusive VAF0.01-0.99 and cohort germline-removal criteria. A distinct CHIP definition used the reported73-gene candidate list with U2AF1 excluded, depth>=20, minAD>=3, specified variant-list membership, association screening and binomial filtering with three TET2 exceptions.',
  implementation_scope_note='Keep the shared-control and matched-pair roles distinct. The two definitions have different thresholds and cohort tests; native supplied-evidence masks preserve them separately. Exact regions, VAF/depth estimators, binomial convention, variant lists, jointly stated association logic and protein-to-genome exception mappings are not supplied here and are not inferred. No original cohort or downstream VEP/association analysis is reproduced.'),
 'P137':dict(primary=53,support=[],reported_edition='2.9.10',
  use_summary='Ran Strelka2 2.9.10 independently to detect short indels in HLA-aligned tumour/normal reads in the Polysolver workflow. Separate MuTect1.16 calls supplied SNVs; Polysolver annotation and consequence/quality rules selected HLA mutations, with additional cross-biopsy second-tier MuTect findings.',
  implementation_scope_note='Strelka2 is the independent indel caller here; it does not replace MuTect1.16, HLA alignment, Polysolver annotation or cross-biopsy rescue. Exact HLA reference, alignments, increased-sensitivity settings and complete commands are unavailable in this paragraph. A reference-explicit caller control does not establish the complete HLA workflow.')}
def require(ok,message):
 if not ok:raise ValueError(message)
def basis(root,name):
 archive=root/'docs/literature/strelka2-workflow-admission/metadata-before.zip'
 if archive.exists():
  with zipfile.ZipFile(archive)as z:return z.read(name)
 return(root/name).read_bytes()
def collect(root,cache):
 papers=json.loads(basis(root,DATA+'/papers.json'));verify_fixed_cohort(root,root/DATA,papers);sources={};contexts=[];other=[];selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16_000_001)
  require(len(raw)<=16_000_000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Whole primary XML differs: '+paper['paper_id']);tree=ET.fromstring(raw)
  require(any((x.text or'').strip().lower()==paper['doi'].lower()for x in tree.findall('front/article-meta/article-id')),'Primary DOI differs');ps=list(collector.paragraphs(tree));selected[paper['paper_id']]=(paper,ps)
  sources[paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256'])
  for p in ps:
   if PATTERN.search(p['match_text']):contexts.append(dict(paper_id=paper['paper_id'],paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=hashlib.sha256(p['text'].encode()).hexdigest()))
  for loc in ['back','front/article-meta/abstract','floats-group','body//supplementary-material','body//table-wrap','body//fig']:
   for node in tree.findall(loc):
    if PATTERN.search(collector.matching_words(node)):other.append(dict(paper_id=paper['paper_id'],location=loc,sha256=hashlib.sha256(ET.tostring(node)).hexdigest()))
 require(len(sources)==250 and not other,'Additional nonparagraph source context requires review')
 require({(x['paper_id'],x['paragraph_index'])for x in contexts}=={('P042',41),('P132',42),('P132',44),('P137',53)},'Whole four-context census differs')
 prior=[x for x in json.loads(basis(root,'tools/literature/reviewed-uses.json'))['reviews']if x['tool_id']=='strelka2'];require(len(prior)==1 and prior[0]['pmcid']==selected['P042'][0]['pmcid'],'Prior source-review population differs')
 definition=next(x for x in json.loads(basis(root,DATA+'/tool-inventory.json'))if x['id']=='strelka2');rows=[];reviews=[]
 for pid,spec in ROLES.items():
  paper,ps=selected[pid];anchor=next(x for x in contexts if x['paper_id']==pid and x['paragraph_index']==spec['primary']);use=next(x for x in paper['tools']if x['tool_id']=='strelka2');require(use['evidence_paragraph_index']==spec['primary']and use['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Existing primary anchor differs');support=[x for x in contexts if x['paper_id']==pid and x['paragraph_index']in spec['support']]
  if pid=='P042':require(prior[0]['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Previously reviewed evidence differs')
  else:
   review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='strelka2',evidence_paragraph_sha256=anchor['paragraph_sha256'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],supporting_evidence=support);collector.validate_supporting_evidence(ps,[review],{'strelka2':definition});reviews.append(review)
  rows.append(dict(paper_id=pid,doi=paper['doi'],pmcid=paper['pmcid'],anchor=anchor,supporting_evidence=support,reported_edition=spec['reported_edition'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],preceding_review_retained_unchanged=pid=='P042',whole_paper_review_open=True))
 return dict(schema_version=1,status='PASS250_PRIMARY_XML_FOUR_CONTEXTS_THREE_STRELKA2_USES',sources=sources,contexts=contexts,other_structures=other,roles=rows,prepared_reviews=reviews,prior_reviews_unchanged=prior,new_primary_reviews_ready=2,expanded_roles_ready=1,new_family_credit=0,new_review_credit=0,catalog_changed=False,whole_goal_complete=False)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
 try:
  value=collect(a.root.resolve(),a.xml_cache.resolve());a.out.mkdir()
  with(a.out/'SOURCE-REVIEW.json').open('x',encoding='utf8',newline='\n')as f:json.dump(value,f,ensure_ascii=False,indent=2);f.write('\n')
  print(json.dumps({k:value[k]for k in['status','new_primary_reviews_ready','expanded_roles_ready','new_family_credit','whole_goal_complete']}))
 except Exception as e:raise SystemExit('FAIL2: preserve whole sources; diagnose before a NEW source audit: '+str(e))
