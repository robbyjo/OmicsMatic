# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck all 250 original XMLs and preserve the three distinct Mutect2 roles.

This source audit does not admit a runtime, rewrite existing reviews, or credit a tool.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,xml.etree.ElementTree as ET,zipfile
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort
ROOT=Path(__file__).resolve().parents[2]
DATA='docs/literature/omics-2023-2026'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])Mutect[ -]?2(?![A-Za-z0-9_])',re.I)
ROLES={
 'P042':dict(primary=41,reported_edition='GATK 4.0',
  use_summary='Called somatic SNVs and short indels with Mutect2 in GATK 4.0 and Strelka2 2.9.10 in the CancerVision matched tumour/normal workflow. Reported high-confidence criteria include tumour alternate reads at least two, normal alternate reads at most one, mapping quality at least 15, tumour VAF at most 5% and population allele frequency at most 1% in the panel of normals.',
  implementation_scope_note='Preserve the literal tumour VAF <=5% bound. The source does not establish the MQ summary, the population-AF estimator, complete caller commands, a precise GATK4.0 patch or caller reconciliation. A GATK PoN flag and POPAF annotation are not that population AF. CRAM preparation, CancerVision and Strelka2 remain separate. Native supplied-metric criteria do not resolve these unknowns. The preceding reviewed use is retained unchanged; this source role adds context, not another reviewed-use count.'),
 'P137':dict(primary=47,reported_edition='4.1.4.1',
  use_summary='Used Mutect2 4.1.4.1 with a targeted-panel BED file and matched normal samples from adjacent muscle after realignment to GRCh38/hg38. Per-patient VCFs were then merged and supplied to Platypus 0.8.1.1 for multiregion variant calling.',
  implementation_scope_note='The target BED, complete command, exact inputs and caller filtering settings are unreported here. Preserve tumour/normal identities and target intervals. Separate HLA MuTect1.16/Polysolver and Strelka2 operations are not this Mutect2 call; no legacy MuTect edition is substituted. A current GATK4.7 software control does not establish historical4.1.4.1 parity, author-input execution, the VCF merge or Platypus analysis.'),
 'P144':dict(primary=25,reported_edition=None,
  use_summary='Called mitochondrial variants with Mutect2 mitochondrial mode, intersected them with an in-house tumour/normal SAMtools-mpileup caller, and excluded hypermutated regions 513-525 and 3105-3109. Retained variants had tumour heteroplasmy strictly above5%, normal heteroplasmy strictly below1%, and at least two supporting tumour reads on each strand. A separately examined1% tumour threshold showed artifacts; the reported final threshold was5%.',
  implementation_scope_note='The Mutect2 edition, complete command, fitted-AF estimator, in-house caller code and reference/indel-overlap conventions are not established by this paragraph. Preserve strict heteroplasmy bounds and inclusive strand-read bounds. Supplied-metric native nucleotide-site masks require an explicitly declared one-based mitochondrial coordinate and independently supplied in-house-caller intersection; they do not reproduce the in-house caller, circular realignment, reference lifting, source filtering fits or whole paper. Do not promote the artifact-prone1% exploratory threshold to the reported final analysis.')
}

def require(ok,message):
 if not ok:raise ValueError(message)
def basis(root,name):
 archive=root/'docs/literature/mutect2-workflow-admission/metadata-before.zip'
 if archive.exists():
  with zipfile.ZipFile(archive)as z:return z.read(name)
 return(root/name).read_bytes()
def collect(root,cache):
 papers=json.loads(basis(root,DATA+'/papers.json'));verify_fixed_cohort(root,root/DATA,papers)
 sources={};contexts=[];other=[];selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16_000_001)
  require(len(raw)<=16_000_000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Whole primary XML differs: '+paper['paper_id'])
  tree=ET.fromstring(raw);require(any((x.text or'').strip().lower()==paper['doi'].lower()for x in tree.findall('front/article-meta/article-id')),'Primary DOI differs')
  ps=list(collector.paragraphs(tree));selected[paper['paper_id']]=(paper,ps)
  sources[paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256'])
  for p in ps:
   if PATTERN.search(p['match_text']):contexts.append(dict(paper_id=paper['paper_id'],paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=hashlib.sha256(p['text'].encode()).hexdigest()))
  for loc in ['front/article-meta/abstract','back','floats-group','body//supplementary-material','body//table-wrap','body//fig']:
   for node in tree.findall(loc):
    if PATTERN.search(collector.matching_words(node)):other.append(dict(paper_id=paper['paper_id'],location=loc,sha256=hashlib.sha256(ET.tostring(node)).hexdigest()))
 require(len(sources)==250 and not other,'Additional nonparagraph Mutect2 context requires review')
 require({(x['paper_id'],x['paragraph_index'])for x in contexts}=={(pid,spec['primary'])for pid,spec in ROLES.items()},'Unreviewed or missing named primary context')
 ledger=json.loads(basis(root,'tools/literature/reviewed-uses.json'));prior=[x for x in ledger['reviews']if x['tool_id']=='mutect2']
 require(len(prior)==1 and prior[0]['pmcid']==selected['P042'][0]['pmcid'],'Previous Mutect2 review population differs; reconcile explicitly')
 definition=next(x for x in json.loads(basis(root,DATA+'/tool-inventory.json'))if x['id']=='mutect2')
 rows=[];reviews=[]
 for pid,spec in ROLES.items():
  paper,ps=selected[pid];anchor=next(x for x in contexts if x['paper_id']==pid);use=next(x for x in paper['tools']if x['tool_id']=='mutect2')
  require(use['evidence_paragraph_index']==spec['primary']and use['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Existing primary observation differs')
  if pid=='P042':require(prior[0]['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Prior reviewed evidence differs')
  else:
   review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='mutect2',evidence_paragraph_sha256=anchor['paragraph_sha256'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],supporting_evidence=[])
   collector.validate_supporting_evidence(ps,[review],{'mutect2':definition});reviews.append(review)
  rows.append(dict(paper_id=pid,doi=paper['doi'],pmcid=paper['pmcid'],anchor=anchor,reported_edition=spec['reported_edition'],use_summary=spec['use_summary'],implementation_scope_note=spec['implementation_scope_note'],preceding_review_retained_unchanged=pid=='P042',whole_paper_review_open=True))
 return dict(schema_version=1,status='PASS250_PRIMARY_XML_THREE_DISTINCT_MUTECT2_ROLES',sources=sources,contexts=contexts,other_structures=other,roles=rows,prepared_reviews=reviews,prior_reviews_unchanged=prior,new_primary_reviews_ready=2,expanded_roles_ready=1,new_family_credit=0,new_review_credit=0,catalog_changed=False,whole_goal_complete=False)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
 try:
  value=collect(a.root.resolve(),a.xml_cache.resolve());a.out.mkdir()
  with(a.out/'SOURCE-REVIEW.json').open('x',encoding='utf8',newline='\n')as f:json.dump(value,f,ensure_ascii=False,indent=2);f.write('\n')
  print(json.dumps({k:value[k]for k in ['status','new_primary_reviews_ready','expanded_roles_ready','new_family_credit','new_review_credit','whole_goal_complete']}))
 except Exception as e:raise SystemExit('FAIL2: preserve whole sources, diagnose before a NEW source audit: '+str(e))
