# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Replay the complete frozen250-paper XML cohort for minfi roles and unreported choices."""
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
PATTERN=re.compile(r'(?<![A-Za-z0-9_])minfi(?![A-Za-z0-9_])',re.I)
CONTEXTS={('P086',40):'7c3ea28bf048c09186f69855ee3fadc8bdc697be9573128a61b3e6663d4f68af',
 ('P173',8):'b013749514287194a273a69dcb7accb52fa71014b8c8530de0449cbd51254def',
 ('P173',9):'1974fa544f4bdab17299fea4641986b3900796506c4922d8b11f64d3cca1d06d',
 ('P185',8):'e365003709007005c2df20ba27caf7de6cb194060b32f6babf8999e6356c522a'}
EXPECTED_BIBLIOGRAPHIC_TEXT=[{'paper_id': 'P092', 'xml_path': 'article/back[3]/ref-list[10]/ref[82]/citation-alternatives[1]/element-citation[0]/article-title[1]', 'part': 'text', 'sha256': '9efc784f9bfac09eaae24d47c63c896ceef26c5cc5b4b865417d001791f1b6f7'}, {'paper_id': 'P092', 'xml_path': 'article/back[3]/ref-list[10]/ref[82]/citation-alternatives[1]/mixed-citation[1]', 'part': 'text', 'sha256': '8c258e7a8bf46230ddb29e4ea3602a1f8ee6d452a56e863b6536dd38341bf1bd'}, {'paper_id': 'P173', 'xml_path': 'article/body[1]/sec[9]/sec[1]/ref-list[0]/ref[43]/mixed-citation[1]/named-content[0]', 'part': 'text', 'sha256': '2b3c557451bf74e25f44f9e0a54f6800208a3cd0a26e9228ebaef6c8c1f0cd5e'}, {'paper_id': 'P185', 'xml_path': 'article/body[1]/sec[12]/sec[1]/ref-list[0]/ref[27]/mixed-citation[1]/named-content[0]', 'part': 'text', 'sha256': '5593a2c9dc30f6d54ac1c759af4d54fde48e368e8954ae2ff2633bf86fe047f2'}]
EXPECTED_BIBLIOGRAPHIC_ATTRIBUTES=[{'paper_id': 'P173', 'xml_path': 'article/body[1]/sec[9]/sec[1]/ref-list[0]/ref[43]/mixed-citation[1]/ext-link[4]', 'attribute': '{http://www.w3.org/1999/xlink}href', 'sha256': '0138972f2c185706b87ae25c5fbabe07335f4fd49ba3a1be4f3047af52918065'}, {'paper_id': 'P185', 'xml_path': 'article/body[1]/sec[12]/sec[1]/ref-list[0]/ref[27]/mixed-citation[1]/ext-link[4]', 'attribute': '{http://www.w3.org/1999/xlink}href', 'sha256': '2cbcd957e43a0d343f06437ac0ab8b3a37e48eefae3acb4b04499ac225ce820f'}]
ROLES={
 'P086':dict(index=40,reported_version='1.40.0',supporting_indices=[],
   reported_operations=['Human-reference Noob preprocessing','Subsequent quantile normalization; function unreported'],
   reported_populations=dict(reference_accession='GSE109381',classes=91,maximum_samples_per_class=20,variable_CpGs=15000,human_mouse_overlap_CpGs=675),
   use_summary='Used minfi1.40.0/Noob to preprocess the human brain-tumor methylation reference from GSE109381. Subsequent steps excluded confounding CpGs, applied quantile normalization and selected15000 variable CpGs before comparison with mouse orthologs.',
   implementation_scope_note='The Noob edition is reported. The later quantile function, its exact options and confounding-CpG list are unreported; noob-quantile is an explicit software profile, not an inferred author function chain. Reference-cohort selection, CpG exclusions/variability ranking, cross-species mapping,675-overlap selection and UMAP are separate author-recipe operations.'),
 'P173':dict(index=8,reported_version=None,supporting_indices=[9],
   reported_operations=['450K background correction and normalization to controls','EPIC bead intensities/detection calling and whole-cohort quantile normalization'],
   reported_populations=dict(LBC1936_samples=861,LBC1936_CpGs=459310,HELIOS_samples=2445,HELIOS_CpGs=837722),
   reported_detection_rule='HELIOS marker call p<0.02; exclude probe call rates<95%.',
   use_summary='Used minfi for background/control normalization of LBC1936 whole-blood450K data and bead-intensity extraction/detection calling in HELIOS EPIC data. HELIOS used whole-cohort quantile normalization, detection p<0.02 for marker calling and exclusion of probes with call rates<95%.',
   implementation_scope_note='The minfi edition and exact preprocessing/quantile function options are unreported. Original default Illumina-control, intensity/detection and quantile profiles are explicit new-analysis choices. LBC set/cohort/duplicate/call-rate and sex-chromosome selection, HELIOS scanning/sex/duplicate exclusions and the author-specific full QC recipe remain separate. Do not normalize ethnic subgroups separately when reproducing the reported HELIOS whole-cohort step.'),
 'P185':dict(index=8,reported_version=None,supporting_indices=[],
   reported_operations=['Compare quantile and functional normalization','Select functional normalization for subsequent analysis'],
   reported_populations=dict(input_EPIC_v1_samples=72,retained_samples=71,retained_CpGs=678267),
   literal_detection_removal_rule='Remove low detection p values (p<0.001).',
   use_summary='Compared quantile and functional normalization with minfi on EPICv1 methylation data, then selected functional normalization for subsequent analysis after exploratory methylation PCA.',
   implementation_scope_note='The minfi edition, exact function arguments/control-PC count and author QC recipe are unreported. The source literally says to remove low detection p values p<0.001; retain this counterintuitive direction without reversing it. Bead-count, autosomal, SNP/cross-reactive-probe and sex-mismatch exclusions, bisulfite QC and PCA are separate operations. A default funnorm profile does not establish historical options or reproduce71 samples/678267 CpGs.')}


def require(value,message):
    if not value:raise ValueError(message)


def pin(raw):return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def collect(root,cache):
    papers=json.loads((root/DATA/'papers.json').read_bytes());verify_fixed_cohort(root,root/DATA,papers)
    sources={};contexts=[];outside=[];attributes=[];anchors={};reviews=[];seen=set();mentions=0
    for paper in papers:
        pid=paper['paper_id'];raw=gzip.decompress((cache/(paper['pmcid']+'.xml.gz')).read_bytes())
        require(pin(raw)['sha256']==paper['xml_sha256'],'Frozen XML changed: '+pid)
        sources[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],**pin(raw));tree=ET.fromstring(raw)
        paras=list(collector.paragraphs(tree));hits=[p for p in paras if PATTERN.search(p['match_text'])]
        texts={p['text'] for p in hits};covered={n for n in tree.iter('p') if collector.words(n) in texts}
        for p in hits:
            key=(pid,p['paragraph_index']);sha=pin(p['text'].encode())['sha256'];require(CONTEXTS.get(key)==sha,'New/changed minfi context: '+str(key));seen.add(key)
            mentions+=len(PATTERN.findall(p['match_text']));contexts.append(dict(paper_id=pid,paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=sha))
        def visit(node,path,inside=False):
            own=inside or node in covered
            for part,skip in [('text',own),('tail',inside)]:
                value=getattr(node,part) or ''
                if not skip and PATTERN.search(value):outside.append(dict(paper_id=pid,xml_path=path,part=part,sha256=pin(value.encode())['sha256'],disposition='minfi method-paper citation; not an additional named minfi preprocessing use'))
            for key,value in node.attrib.items():
                if PATTERN.search(value):attributes.append(dict(paper_id=pid,xml_path=path,attribute=key,sha256=pin(value.encode())['sha256'],disposition='bibliographic OpenURL parameters; no function/edition inference'))
            for i,child in enumerate(node):visit(child,path+'/'+child.tag+'['+str(i)+']',own)
        visit(tree,tree.tag)
        uses=[u for u in paper['tools'] if u['tool_id']=='minfi']
        if pid not in ROLES:require(not uses,'New uncensused primary minfi use: '+pid);continue
        role=ROLES[pid];require(len(uses)==1,'Exactly one primary minfi anchor required');use=uses[0]
        require(use['evidence_paragraph_index']==role['index'] and use['evidence_paragraph_sha256']==CONTEXTS[(pid,role['index'])]
            and use['version_reported_near_name']==role['reported_version'],'Raw primary anchor/edition changed: '+pid)
        support=[dict(paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=CONTEXTS[(pid,p['paragraph_index'])]) for p in hits if p['paragraph_index'] in role['supporting_indices']]
        require(len(support)==len(role['supporting_indices']),'Complete supporting method roles required')
        review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='minfi',evidence_paragraph_sha256=use['evidence_paragraph_sha256'],use_summary=role['use_summary'],implementation_scope_note=role['implementation_scope_note'],supporting_evidence=support)
        collector.validate_supporting_evidence(paras,[review],{'minfi':dict(pattern=PATTERN.pattern)});reviews.append(review)
        anchors[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],paragraph_index=role['index'],paragraph_sha256=use['evidence_paragraph_sha256'],reported_version=role['reported_version'],supporting_evidence=support)
    require(len(sources)==250 and seen==set(CONTEXTS) and len(reviews)==3,'Complete frozen population and four primary method paragraphs required')
    require([{k:x[k] for k in ['paper_id','xml_path','part','sha256']} for x in outside]==EXPECTED_BIBLIOGRAPHIC_TEXT,'New/changed non-paragraph minfi text requires review')
    require([{k:x[k] for k in ['paper_id','xml_path','attribute','sha256']} for x in attributes]==EXPECTED_BIBLIOGRAPHIC_ATTRIBUTES,'New/changed minfi attribute requires review')
    return dict(schema_version=1,status='PASS_COMPLETE_FROZEN_MINFI_SOURCE_ROLE_CENSUS',primary_sources=sources,named_paragraphs=contexts,
        remaining_text_contexts=outside,attribute_contexts=attributes,anchors=anchors,paper_roles=ROLES,primary_review_candidates=reviews,
        counts=dict(papers=250,relevant_primary_use_papers=3,paragraph_contexts=len(contexts),named_mentions=mentions,remaining_text_contexts=len(outside),attribute_contexts=len(attributes),primary_review_candidates=3),
        source_reviewers={n:pin((root/n).read_bytes()) for n in ['tools/literature/minfi140/source_audit.py','tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py']},
        bibliographic_only_paper_disposition={'P092':'The minfi method-paper citation supports the explicitly named bumphunter1.36.0 matchGenes nearest-gene annotation operation. It does not establish a minfi preprocessing role.'},
        review_ledger_read_or_modified=False,raw_primary_text_published=False,original_runtime_qualified=False,
        author_recipe_reproduced=False,catalog_modified=False,new_family_credit=0,whole_goal_complete=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--xml-cache',type=Path,required=True);parser.add_argument('--out',type=Path);parser.add_argument('--check',type=Path);args=parser.parse_args()
    require((args.out is None)!=(args.check is None),'Choose NEW --out or existing --check')
    report=collect(args.root.resolve(),args.xml_cache.resolve())
    if args.out:
        with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    else:require(json.loads(args.check.read_bytes())==report,'Saved complete source census differs')
    print(json.dumps(dict(status=report['status'],counts=report['counts'])))
