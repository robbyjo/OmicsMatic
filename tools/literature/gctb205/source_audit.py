# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay all frozen primary sources; distinguish GCTB's R, RC and S roles."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort

DATA='docs/literature/omics-2023-2026'
PATTERN=re.compile(r'(?<![A-Za-z0-9_])(?:SBayesR(?:C)?|GCTB)(?![A-Za-z0-9_])',re.I)
CONTEXTS={
 ('P105',55):'aec58719c0826f8ccbb8d62ca28fec75d375b7f7c090130a556221a475c6b7cf',
 ('P140',54):'b9b2360db6267a105c5d5b7ed93f1733c1d92a7aa90335339e407dd39bf934b7',
 ('P141',12):'10d564c384bcb0522f7f812bafba3ab0c6088166d2c2b1cad37a8dcbdc96dc18',
 ('P141',55):'2c4020bf555354e571be311f67c99fb37d6f4bd796e068131469ac67dea637df',
 ('P240',14):'a862f1127ec1fe379c716ed70147d148a841ee36e7f6d04831a1c2f502efbf5b'}
ROLES={
 'P140':dict(index=54,model='SBayesR',reported_provider='GCTB',reported_provider_version='2.05beta_Linux',reported_model_version=None,supporting_indices=[],
  use_summary='Used SBayesR within GCTB v2.05beta_Linux to shrink field-specific GWAS SNP effects while accounting for LD, then constructed educational-field polygenic indices in independent Dutch Lifelines data.',
  implementation_scope_note='The paragraph explicitly reports provider GCTB v2.05beta_Linux while the preserved extractor near-name version is null. LD is attributed to European-associated-ancestry UK Biobank individuals; its exact release, matrix, command and MCMC options are unreported. Mid-parental PGI adjustment and observed/imputed parental genotypes from snipar are separate operations. Do not replace the stated reference, infer an author command or reproduce a direct-effect claim from a software control.'),
 'P141':dict(index=55,model='SBayesRC',reported_provider='GCTB (code availability)',reported_provider_version=None,reported_model_version=None,supporting_indices=[12],
  use_summary='Used SBayesRC to estimate common-variant weights for PRS, alongside PRS-CS, and combined common-variant scores with separately estimated RareEffect rare-variant scores to compare prediction.',
  implementation_scope_note='Keep SBayesRC distinct from SBayesR: the original edition, functional annotations, LD data and complete command are unreported. Code availability links SBayesRC to GCTB without establishing an edition. The 8:2 split, rare-gene P<2.5e-6 selection/top-ten fallback, RareEffect estimates, two burden constructions and composite-score regression are separate. SBayesRC does not establish that it estimated rare-variant effects. A new explicit provider/control does not reproduce the author cohort or prediction accuracy.'),
 'P240':dict(index=14,model='SBayesR',reported_provider=None,reported_provider_version=None,reported_model_version=None,supporting_indices=[],
  use_summary='Used SBayesR with MDD meta-analysis summary statistics to generate the MDD polygenic score; weights for four other traits were taken from the PGS Catalog.',
  implementation_scope_note='The SBayesR/provider edition, LD release and exact command are unreported. Do not attribute the other four PGS Catalog scores to SBayesR. Residualizing scores on ten genetic PCs, Z scoring, weighted/unweighted sex-adjusted phenome scans and Bonferroni correction across1117 phecodes (reported4.44e-5) are separate steps. Predominantly European-ancestry discovery data are stated; do not silently select a different LD ancestry.')}
SEPARATE_ROLE=dict(paper_id='P105',paragraph_index=55,model='SBayesS',reported_provider='GCTB',reported_provider_version='2.0',
 use_summary='Used SBayesS in GCTB v2.0 to estimate PUD SNP heritability, polygenicity and the relationship of minor-allele frequency to effect-size variance (negative-selection parameter S).',
 disposition='A separate model/use missing from the current selected tool inventory; retain as an unadmitted recovery candidate. It is neither SBayesR polygenic scoring nor an extra existing SBayesR membership.',
 original_runtime_qualified=False,new_family_credit=0,new_observation_credit=0)
OUTSIDE=[
 dict(paper_id='P141',xml_path='article/back[3]/notes[7]/p[4]',part='text',sha256='1193084b000fcf95c83afbe38eb7b1a1d24ac2ae6a29e2fa9c970fa605a51e51'),
 dict(paper_id='P141',xml_path='article/back[3]/notes[7]/p[4]/ext-link[0]',part='text',sha256='4082e55924813644e57ded2ad60068ee0d7b5d62dc96cd25fde8fbe1cc0def9d')]
ATTRIBUTES=[
 dict(paper_id='P105',xml_path='article/body[1]/sec[3]/sec[13]/p[1]/ext-link[0]',attribute='{http://www.w3.org/1999/xlink}href',sha256='204b4b4960745c50c4881d181ebf267e7d5ccc279ecba2b6509c4f3cf3270a1f'),
 dict(paper_id='P141',xml_path='article/back[3]/notes[7]/p[4]/ext-link[0]',attribute='{http://www.w3.org/1999/xlink}href',sha256='4082e55924813644e57ded2ad60068ee0d7b5d62dc96cd25fde8fbe1cc0def9d')]


def require(value,message):
    if not value:raise ValueError(message)


def pin(raw):return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def collect(root,cache):
    papers=json.loads((root/DATA/'papers.json').read_bytes());verify_fixed_cohort(root,root/DATA,papers)
    sources={};contexts=[];outside=[];attributes=[];anchors={};reviews=[];seen=set()
    for paper in papers:
        pid=paper['paper_id'];raw=gzip.decompress((cache/(paper['pmcid']+'.xml.gz')).read_bytes())
        require(pin(raw)['sha256']==paper['xml_sha256'],'Frozen XML changed: '+pid)
        sources[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],**pin(raw));tree=ET.fromstring(raw)
        paras=list(collector.paragraphs(tree));hits=[p for p in paras if PATTERN.search(p['match_text'])]
        covered={n for n in tree.iter('p')if collector.words(n)in {p['text']for p in hits}}
        for p in hits:
            key=(pid,p['paragraph_index']);sha=pin(p['text'].encode())['sha256']
            require(CONTEXTS.get(key)==sha,'New/changed named context requires review: '+str(key));seen.add(key)
            contexts.append(dict(paper_id=pid,paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=sha,
                disposition='Separate SBayesS genetic-architecture role; unadmitted recovery candidate'if pid=='P105'else'Positive current SBayesR/RC membership'))
        def visit(node,path,inside=False):
            own=inside or node in covered
            for part,skip in [('text',own),('tail',inside)]:
                value=getattr(node,part)or''
                if not skip and PATTERN.search(value):outside.append(dict(paper_id=pid,xml_path=path,part=part,sha256=pin(value.encode())['sha256']))
            for key,value in node.attrib.items():
                if PATTERN.search(value):attributes.append(dict(paper_id=pid,xml_path=path,attribute=key,sha256=pin(value.encode())['sha256']))
            for i,child in enumerate(node):visit(child,path+'/'+child.tag+'['+str(i)+']',own)
        visit(tree,tree.tag)
        uses=[u for u in paper['tools']if u['tool_id']=='sbayesr']
        if pid not in ROLES:
            require(not uses,'Unexpected current SBayesR membership: '+pid);continue
        role=ROLES[pid];require(len(uses)==1,'One existing selected raw anchor required');use=uses[0]
        require(use['evidence_paragraph_index']==role['index']and use['evidence_paragraph_sha256']==CONTEXTS[(pid,role['index'])]
            and use['version_reported_near_name']is None,'Preserve original raw source anchor and null near-name edition: '+pid)
        support=[dict(paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=CONTEXTS[(pid,p['paragraph_index'])])for p in hits if p['paragraph_index']in role['supporting_indices']]
        require(len(support)==len(role['supporting_indices']),'Every supporting source paragraph required')
        review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='sbayesr',evidence_paragraph_sha256=use['evidence_paragraph_sha256'],
            use_summary=role['use_summary'],implementation_scope_note=role['implementation_scope_note'],supporting_evidence=support)
        collector.validate_supporting_evidence(paras,[review],{'sbayesr':dict(pattern=PATTERN.pattern)});reviews.append(review)
        anchors[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],paragraph_index=role['index'],paragraph_sha256=use['evidence_paragraph_sha256'],
            raw_version_reported_near_name=None,reported_provider_version=role['reported_provider_version'],supporting_evidence=support)
    require(len(sources)==250 and seen==set(CONTEXTS)and len(reviews)==3,'Complete source/candidate population required')
    require(outside==OUTSIDE and attributes==ATTRIBUTES,'New/changed outside text or URL requires semantic review')
    return dict(schema_version=1,status='PASS_COMPLETE_FROZEN_GCTB_R_RC_AND_SEPARATE_S_SOURCE_ROLE_CENSUS',
        primary_sources=sources,named_paragraphs=contexts,remaining_text_contexts=outside,attribute_contexts=attributes,
        outside_dispositions='Two P141 code-availability text nodes link SBayesRC to GCTB; no edition or additional membership is inferred. P105 URL identifies its separate SBayesS provider.',
        anchors=anchors,paper_roles=ROLES,primary_review_candidates=reviews,separate_unadmitted_recovery_candidate=SEPARATE_ROLE,
        counts=dict(papers=250,paragraph_contexts=5,existing_SBayesR_RC_memberships=3,existing_membership_paragraphs=4,separate_SBayesS_recovery_candidates=1,
            remaining_text_contexts=2,attribute_contexts=2,primary_review_candidates=3),
        source_reviewers={n:pin((root/n).read_bytes())for n in ['tools/literature/gctb205/source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py']},
        review_ledger_read_or_modified=False,raw_primary_text_published=False,original_runtime_qualified=False,catalog_modified=False,
        new_family_credit=0,new_primary_review_credit=0,new_observation_credit=0,whole_goal_complete=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--xml-cache',type=Path,required=True)
    group=parser.add_mutually_exclusive_group(required=True);group.add_argument('--out',type=Path);group.add_argument('--check',type=Path);args=parser.parse_args()
    result=collect(args.root.resolve(),args.xml_cache.resolve())
    if args.check:require(json.loads(args.check.read_bytes())==result,'Complete frozen source census differs')
    else:
        require(not args.out.exists(),'NEW source census required')
        with args.out.open('x',encoding='utf8',newline='\n')as stream:stream.write(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],counts=result['counts'],catalog_modified=False)))
