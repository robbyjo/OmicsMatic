"""Reconcile the full frozen primary corpus for Bismark and cemba-data/YAP."""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET
import zipfile
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort

ROOT=Path(__file__).resolve().parents[2]
DATA='docs/literature/omics-2023-2026'
FOLDER='docs/literature/bismark-yap-workflow-admission'
NOTE_BISMARK=('Original Bismark0.16.2/Bowtie2.4.1 WGBS/SE and explicit0.20.0/0.20.1 mapping contexts are qualified. WGBS sample deduplication precedes explicitly declared same-cell-type replicate concatenation and original methylation extraction, with complete native reference/report checks. YAP uses separate R1 PBAT/R2 directional streams, original MAPQ10/coordinate sort and per-end Picard3.0.0 removal, then original ALLCools1.0.8 profiles; two-pass contacts consume pre-Picard ends. Paper0.20/2.3 patches remain unresolved, and deposited two-pass Bowtie1 differs from Methods Bowtie2. Inputs, references, header policy and engine basis are explicit; no preprocessing, biological independence, author settings or whole-paper reproduction is inferred. Native P046/P061 supplied-metric criteria are separate components, without extra family credit.')
NOTE_YAP=('Scoped original cemba-data/YAP1.6.8 mapping from complete declared already-demultiplexed cell FASTQ cohorts is qualified: source two-Cutadapt stages, one-pass snmC or two-pass snm3C with source-bound native splitting, original Bismark/SAMtools/Picard processing, ALLCools BAM-to-ALLC and one-pass merged-CpG extraction, and the whole unmodified two-pass contact module. Preserve literal names/read-length anchors, strict min_gap, Pandas chromosome-index inference and GNU-sort keys/deduplication. Deposited Bowtie1 versus Methods Bowtie2 is an explicit selection; author patch identities remain unresolved. Demultiplexing/barcode recipes, automatic paper cell QC, broader framework modes, ALLCools dataset/clustering/DMR roles and biological/whole-paper reproduction remain separate. This is one scoped upstream family, with no separate native splitter/criteria credit.')
ROLES={
 'P046:bismark':dict(paper_id='P046',tool_id='bismark',primary=34,support=[],reported_edition='0.16.2',
  use_summary='Aligned paired-end WGBS reads to hg38 with Bismark0.16.2 and Bowtie2.4.1 after TrimGalore0.6.6 adapter/end trimming. Removed duplicates per sample before merging same-cell-type replicates, then extracted methylation for each cytosine context. Lambda spike-ins assessed conversion>99%; downstream cytosines required coverage>=10.',
  implementation_scope_note='Qualified original WGBS execution preserves per-sample deduplication before explicit same-cell-type replicate concatenation and complete original extraction. The declared first-header policy requires identical ordered SQ/RG records; that is a supported context, not an inferred author command. Original preprocessing and specimen/reference provenance must be supplied. Separate supplied-metric conversion/coverage criteria do not reproduce the biological study.'),
 'P053:bismark':dict(paper_id='P053',tool_id='bismark',primary=52,support=[],reported_edition='0.20; Bowtie2 2.3',
  use_summary='Used Bismark0.20 with Bowtie2.3 as the alignment component of YAP1.6.8, with one-pass mapping for snmC and two-pass mapping for snm3C. Human, macaque, marmoset and mouse reads used hg38, Mmul_10, calJac4 and mm10, respectively.',
  implementation_scope_note='The Methods do not resolve Bismark/Bowtie patch versions; the deposited two-pass template selects Bowtie1. Both explicit0.20 tags and separately declared deposited/Methods engine contexts are qualified, without identifying an author patch. The YAP adapter starts with supplied demultiplexed FASTQs and preserves per-end Picard processing and source methylome/contact calls; biological provenance and upstream demultiplexing remain separate.'),
 'P053:cemba-data':dict(paper_id='P053',tool_id='cemba-data',primary=52,support=[],reported_edition='1.6.8',
  use_summary='Processed single-cell methylome/chromatin-contact reads with cemba-data/YAP1.6.8: Cutadapt2.10 demultiplexing, read QC, one-pass snmC/two-pass snm3C alignment, SAMtools1.9/Picard3.0.0 BAM processing, ALLCools1.0.8 methylome profiles and chromatin-contact calling.',
  implementation_scope_note='Available scoped mapping begins with the entire declared already-demultiplexed cell FASTQ cohort; upstream demultiplexing/barcode recipes are not implemented by this mapping command. Preserve R1 PBAT/R2 directional mapping, native source-bound splitting, per-end Picard removal and pre-Picard contact input. Source-specific name/anchor/Pandas/GNU-sort behavior remains unchanged. Paper cell QC, broader framework modes and biological replication remain separate.'),
 'P061:bismark':dict(paper_id='P061',tool_id='bismark',primary=53,support=[54],reported_edition='0.20; Bowtie2 2.3'),
 'P061:cemba-data':dict(paper_id='P061',tool_id='cemba-data',primary=53,support=[54],reported_edition='1.6.8')}
SOFTWARE_CONTEXTS={('P046',34),('P053',52),('P061',53),('P061',54)}
GENE_CONTEXTS={('P015',22),('P015',23),('P015',35),('P015',44),('P018',5),('P018',22),('P233',3),('P233',39),('P233',41)}
OTHER_CONTEXTS={
 ('P005','back',1):('230160ba99bedca430a7c62e5dcccd0a76c5e0b2855cd71e2f9d6ef4a62cd290','Extended-data caption compares nuclear YAP protein in Ccn1-positive and negative astrocytes; no software credit'),
 ('P015','front/article-meta/abstract',1):('89814764d98d8fd8da8fa2882aca95dc487ba6c065c967f9787a3c6a5652ffb7','YAP inactivation in the trunk-patterning mechanism; no software credit'),
 ('P015','body//fig',5):('7d4a2410ed3936ba224c424803eef918e24c2483cf75275fbc687289bbf5c9b7','Fig3 YAP signalling, TRULI activation and S5A-GFP perturbation; no software credit'),
 ('P015','body//fig',7):('ee2b1c148d044299bf6d9a9de8cc1cfb523c55176f2078f3e79eb1514d03e7e2','Extended Data Fig4 YAP protein localization and activation; no software credit'),
 ('P215','back',1):('9b026a70d1090f3dc5f25f3d15e0259c2c30e6ebf88835f4c06519bcc601e1da','Reference bib74 concerns Yap/Taz in neural-crest craniofacial development; no software credit')}
ADDITIONAL_CONTEXTS={
 ('P010', 'named-content', 'text', 'f47ddad0e4a4dedea5f997e923a427de52939e7876530d66573876ef7ebbc9ea'):'Cited YAP/TAZ stromal-cell ageing biology; no software-family credit',
 ('P015', 'title', 'text', '4cfb022602cd1e8a3472ef1f688f217aef1bfd29b37575d824d0d370ee1a46a5'):'Section title names YAP regulation of WNT/TBXT; no software-family credit',
 ('P015', 'named-content', 'text', '1c1ecd69d32b6c85edd8b1b3d97b1391e0860d4c86441e5b61fc319978ad3fa2'):'Cited Hippo/YAP oncoprotein biology; no software-family credit',
 ('P015', 'named-content', 'text', 'c29a7c5e8adc8ad9967ddaebb517d6be5c86fbae442e4ff28bfe5f461c8ceec4'):'Cited Yap-dependent segmentation-clock biology; no software-family credit',
 ('P015', 'named-content', 'text', 'c6110440cd1bc0d48d20afbe360aeaf3320ed94bff1ffa3c38cef43b079c6de4'):'Cited Yap-dependent tissue proliferation biology; no software-family credit',
 ('P015', 'named-content', 'text', '6f76b550c9208018532ec44b8359ba03dcadcfe167e33bcac7a43c3241d8ab51'):'Cited YAP/TEAD cancer biology; no software-family credit',
 ('P015', 'named-content', 'text', '2d7b8ad9a4f49fafa8cfc67a8b77eb715278fe46abd68432b4c5b61fa1243eb2'):'Cited YAP/TAZ Wnt biology; no software-family credit',
 ('P015', 'named-content', 'text', '0cfcc648e54218728fbb1a5b1bc58a12f7f91438b3b83522125872ba1ce1700d'):'Cited Hippo-YAP lineage biology; no software-family credit',
 ('P018', 'named-content', 'text', '47fadca4e187122c68c2499b91996bdda1b7e98568d244561b11bda199a41a57'):'Cited YAP/TAZ cancer biology; no software-family credit',
 ('P018', 'named-content', 'text', '7858e6c7a16907e1fb8a5e82bb42416a53637e54af891fcf71297b0870ba461e'):'Cited CCN-Hippo-YAP cell biology; no software-family credit',
 ('P046', 'named-content', 'text', '6741b511c21d028b28522c9481843fa78d8cc7750535f5628c06b143f025a923'):'Bismark bibliography supports existing P046 use; no additional use; no software-family credit',
 ('P055', 'named-content', 'text', '16f3625cb4dd747dbcc2a796690e3741ecf207d0e8334241680b64dba8386b13'):'Yap is the cited author E-L Yap, not mapping software; no software-family credit',
 ('P061', 'named-content', 'text', '0564917e0cafb4b82a09bfc78669c11ea008a67027ab50fe540f14c5dee0ddd4'):'Bismark bibliography supports existing P061 use; no additional use; no software-family credit',
 ('P161', 'named-content', 'text', 'a48af85ee987db740d61e5464bc43f7e511d64ccf32ad4dc00746470686a5905'):'Cited YAP/TAZ transcription-factor biology; no software-family credit',
 ('P165', 'named-content', 'text', 'f9d0b0c9c6dc419e2470fddc189810b67fc63175bd767cab6fc3bb77d0d260d1'):'Cited YAP/TAZ epithelial regeneration biology; no software-family credit',
 ('P175', 'named-content', 'text', '75a9407f20d86562382c0ddf47dd889e5061a902d4371d250c364aad22bec341'):'Yap is the cited author C X Yap, not mapping software; no software-family credit',
 ('P223', 'named-content', 'text', '6c396e8504381407d3946d65578c83d4c5d80b527db9be5fe02e0d7bb66b07ba'):'Yap is the cited author P Yap, not mapping software; no software-family credit',
 ('P245', 'named-content', 'text', '98d0af1743a26bae550e64ef628760bea622cfd594296542456b486d9983138a'):'Yap is the cited author C X Yap, not mapping software; no software-family credit',
}
PATTERN=re.compile(r'(?<![A-Za-z0-9_])(?:Bismark|cemba[-_]data|YAP)(?![A-Za-z0-9_])',re.I)
SOFTWARE=re.compile(r'(?<![A-Za-z0-9_])(?:Bismark|cemba[-_]data)(?![A-Za-z0-9_])',re.I)

def require(ok,message):
 if not ok:raise ValueError(message)

def basis(root,name):
 archive=root/FOLDER/'metadata-before.zip'
 if archive.exists():
  with zipfile.ZipFile(archive)as z:return z.read(name)
 return(root/name).read_bytes()

def remaining_text_contexts(tree,paragraphs,paper_id):
 """Review all XML text/tail nodes outside the named paragraph/structure census."""
 texts={p['text']for p in paragraphs};covered={n for n in tree.iter('p')if collector.words(n)in texts}
 for location in ['back','front/article-meta/abstract','floats-group','body//supplementary-material','body//table-wrap','body//fig']:covered.update(tree.findall(location))
 rows=[]
 def visit(node,inside=False):
  own=inside or node in covered
  for part,skip in [('text',own),('tail',inside)]:
   if skip or not PATTERN.search(getattr(node,part)or''):continue
   digest=hashlib.sha256(ET.tostring(node)).hexdigest();key=(paper_id,node.tag,part,digest)
   require(key in ADDITIONAL_CONTEXTS,'Unreviewed remaining XML text/alias: '+str(key))
   rows.append(dict(paper_id=paper_id,tag=node.tag,part=part,xml_node_sha256=digest,classification=ADDITIONAL_CONTEXTS[key]))
  for child in node:visit(child,own)
 visit(tree);return rows

def collect(root,cache):
 papers=json.loads(basis(root,DATA+'/papers.json'));verify_fixed_cohort(root,root/DATA,papers)
 sources={};contexts=[];excluded=[];other=[];additional=[];selected={}
 for paper in papers:
  with gzip.open(cache/(paper['pmcid']+'.xml.gz'),'rb')as stream:raw=stream.read(16000001)
  require(len(raw)<=16000000 and hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Whole primary XML differs: '+paper['paper_id']);tree=ET.fromstring(raw)
  require(any((x.text or'').strip().lower()==paper['doi'].lower()for x in tree.findall('front/article-meta/article-id')),'Primary DOI differs')
  ps=list(collector.paragraphs(tree));selected[paper['paper_id']]=(paper,ps)
  additional.extend(remaining_text_contexts(tree,ps,paper['paper_id']))
  sources[paper['paper_id']]=dict(pmcid=paper['pmcid'],doi=paper['doi'],bytes=len(raw),sha256=paper['xml_sha256'])
  for p in ps:
   if not PATTERN.search(p['match_text']):continue
   key=(paper['paper_id'],p['paragraph_index']);row=dict(paper_id=key[0],paragraph_index=key[1],section=p['section'],paragraph_sha256=hashlib.sha256(p['text'].encode()).hexdigest())
   if key in SOFTWARE_CONTEXTS:
    require(SOFTWARE.search(p['match_text'])is not None,'Expected explicit named mapping/QC context');contexts.append(row)
   else:
    require(key in GENE_CONTEXTS and not SOFTWARE.search(p['match_text']),'Unreviewed alias/software paragraph: '+str(key));row['classification']='YAP protein/signalling/experimental perturbation, not the cemba-data mapping software';excluded.append(row)
  for location in ['back','front/article-meta/abstract','floats-group','body//supplementary-material','body//table-wrap','body//fig']:
   for index,node in enumerate(tree.findall(location),1):
    text=collector.matching_words(node)
    if not PATTERN.search(text):continue
    key=(paper['paper_id'],location,index);digest=hashlib.sha256(ET.tostring(node)).hexdigest()
    require(key in OTHER_CONTEXTS and digest==OTHER_CONTEXTS[key][0]and SOFTWARE.search(text)is None,'Unreviewed nonparagraph alias/software context: '+str(key))
    other.append(dict(paper_id=paper['paper_id'],location=location,index=index,node_id=node.get('id'),xml_node_sha256=digest,classification=OTHER_CONTEXTS[key][1]))
 require(len(sources)==250 and {(x['paper_id'],x['paragraph_index'])for x in contexts}==SOFTWARE_CONTEXTS and {(x['paper_id'],x['paragraph_index'])for x in excluded}==GENE_CONTEXTS,'Whole named-context census differs')
 require({(x['paper_id'],x['location'],x['index'])for x in other}==set(OTHER_CONTEXTS),'Whole nonparagraph context census differs')
 require(len(additional)==18 and {(x['paper_id'],x['tag'],x['part'],x['xml_node_sha256'])for x in additional}==set(ADDITIONAL_CONTEXTS),'Whole remaining XML text census differs')
 ledger=json.loads(basis(root,'tools/literature/reviewed-uses.json'))['reviews'];prior=[x for x in ledger if x['tool_id']in{'bismark','cemba-data'}]
 require(len(prior)==2 and all(x['pmcid']==selected['P061'][0]['pmcid']for x in prior),'Existing P061 review population differs')
 definitions={x['id']:x for x in json.loads(basis(root,DATA+'/tool-inventory.json'))};rows=[];reviews=[]
 for key,spec in ROLES.items():
  pid,tid=spec['paper_id'],spec['tool_id'];paper,ps=selected[pid];anchor=next(x for x in contexts if(x['paper_id'],x['paragraph_index'])==(pid,spec['primary']));use=next(x for x in paper['tools']if x['tool_id']==tid)
  require(use['evidence_paragraph_index']==spec['primary']and use['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Original primary anchor differs')
  support=[x for x in contexts if x['paper_id']==pid and x['paragraph_index']in spec['support']]
  if pid=='P061':
   previous=next(x for x in prior if x['tool_id']==tid);require(previous['doi']==paper['doi']and previous['evidence_paragraph_sha256']==anchor['paragraph_sha256'],'Previously reviewed primary source differs');summary=previous['use_summary'];note=previous['implementation_scope_note']
  else:
   summary=spec['use_summary'];note=spec['implementation_scope_note'];review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id=tid,evidence_paragraph_sha256=anchor['paragraph_sha256'],use_summary=summary,implementation_scope_note=note,supporting_evidence=support);collector.validate_supporting_evidence(ps,[review],{tid:definitions[tid]});reviews.append(review)
  row=dict(paper_id=pid,doi=paper['doi'],pmcid=paper['pmcid'],tool_id=tid,anchor=anchor,supporting_evidence=support,reported_edition=spec['reported_edition'],use_summary=summary,implementation_scope_note=note,current_coverage_note=NOTE_BISMARK if tid=='bismark'else NOTE_YAP,preceding_review_and_observation_retained_unchanged=pid=='P061',whole_paper_review_open=True)
  if pid=='P061':row['source_QC_facts']=dict(mCCC_strict_lt=0.05,mCH_strict_lt=0.2,mCG_strict_gt=0.5,final_reads_strict_gt=500000,final_reads_strict_lt=10000000,mapping_rate_strict_gt=0.5,snm3C_cis_separation_strict_gt=2500,snm3C_cis_long_contacts_strict_gt=50000,lambda_nonconversion_observed_lt_0_01_is_not_an_additional_filter=True,automatic_QC_imposed_by_mapping_adapter=False)
  rows.append(row)
 return dict(schema_version=1,status='PASS250_PRIMARY_XML_FIVE_USES_FOUR_SOFTWARE_CONTEXTS_NINE_BIOLOGY_ALIASES',sources=sources,contexts=contexts,excluded_biology_alias_contexts=excluded,other_structures=other,additional_XML_text_contexts=additional,all_XML_text_and_tail_nodes_checked=True,roles=rows,prepared_reviews=reviews,prior_reviews_unchanged=prior,new_family_credit=0,new_review_credit=0,raw_primary_text_published=False,whole_goal_complete=False)

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--xml-cache',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();value=collect(a.root.resolve(),a.xml_cache.resolve());a.out.write_text(json.dumps(value,indent=2,ensure_ascii=False)+'\n',encoding='utf8');print(value['status'])
