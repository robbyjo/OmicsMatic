"""Replay every frozen primary XML for Cluster-Buster roles without publishing article text."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort

ROOT = Path(__file__).resolve().parents[2]
DATA = 'docs/literature/omics-2023-2026'
PATTERN = re.compile(r'(?<![A-Za-z0-9_])(?:Cluster[-\s–−]?Buster|cbust)(?![A-Za-z0-9_])',re.I)
CONTEXTS = {
    ('P047',83):'57e8876e77a511b1cdb778bded7585962583350e28834379e0d76c30b84aef5e',
    ('P047',85):'7ade7d85d77f5098ae20bbc440b59f4b9cecfa6650dcf8a80cd0851b1e318ae0',
    ('P061',94):'3ecb6de82e680d8b65cc2e1a33d3aa9b5a666bba6f890ae079bb06810b5bf5bf',
    ('P061',95):'f3998ee4cb4f5c77c3c184fbf32a4ae6ffad04bddb0f45c22d5c9a8133d5d9d3',
    ('P065',42):'0a3aa889f53f61cb9df3a9224d3737530b57d7fe4a43ed61ecaab45b77848f85',
    ('P065',43):'536330d3563d371a28e84c4b3fcbaff37c14a8b77abbd0fb163a98a3cbc251df'}
ROLES = {
 'P047':dict(index=83,role='SCENIC+ grouped-PWM HMM scanning over DMRs; motif occurrence supports TF–DMR network edges',
    reported_version=None,reported_scan_options=None,reported_motif_pwms=49504,reported_motif_groups=8045,
    reported_grouping_provider='SCENIC+ authors; TOMTOM PWM-distance clustering',
    use_summary='Scanned SCENIC+ motif groups together with Cluster-Buster HMMs over DMRs; used predicted TF-binding sites in TF–DMR network edges.',
    implementation_scope_note='Requires complete grouped motif matrices and DMR sequences plus the original scanner. The paper reports 49,504 PWMs in 8,045 groups; scanner edition, gap and score options are unreported. Downstream correlation/significance and complete author GRN remain separate.'),
 'P061':dict(index=94,role='SCENIC+ grouped-PWM HMM scanning and cisTarget leading-edge motif occurrence in DMRs',
    reported_version=None,reported_scan_options=None,reported_motif_pwms=49504,reported_motif_groups=8045,
    reported_grouping_provider='SCENIC+ authors; TOMTOM PWM-distance clustering',
    downstream_cistarget_nes_cutoff=3,clusterbuster_leading_edge_score_cutoff=None,
    use_summary='Scanned grouped motif PWMs over DMRs with hidden Markov models.',
    implementation_scope_note='The existing primary review remains exact. The full source role also uses cisTarget recovery and leading-edge assignment; NES > 3 is a cisTarget enrichment rule, not a reported Cluster-Buster scan threshold. Scanner edition/options and author grouping inputs remain unreported.'),
 'P065':dict(index=42,role='TF-MoDISco-derived motif-instance annotation during synthetic enhancer evolution',
    reported_version=None,reported_scan_options={'cluster_score':0,'motif_score':3},
    reported_pattern_provider='TF-MoDISco0.5.5.4; KC step1 and MEL step4; information-content trimming threshold0.1; .cb matrices',
    reported_downstream='Keep motif instances, merge overlapping hits using BEDTools2.30.0, retain hits above per-motif mean + standard deviation of random-sequence scores',
    reported_standard_deviation_ddof=None,reported_bedtools_merge_arguments=None,
    use_summary='Scanned TF-MoDISco-derived .cb patterns on every mutational step and random sequences using Cluster-Buster -c 0 -m 3; selected motif instances for overlap merging and per-motif random-score thresholds.',
    implementation_scope_note='Run the original scanner on complete prepared patterns and sequences with the explicitly reported -c 0 -m 3. Pattern discovery/trimming, BEDTools merge details, random-background membership and the standard-deviation convention require separate explicit inputs/settings; scanner edition is unreported.')}


def require(value,message):
    if not value:raise ValueError(message)


def identity(raw):
    return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def collect(root,cache):
    papers=json.loads((root/DATA/'papers.json').read_bytes())
    verify_fixed_cohort(root,root/DATA,papers)
    sources={};contexts=[];outside=[];attributes=[];seen=set();reviews=[];existing=[];anchors={}
    ledger=json.loads((root/'tools/literature/reviewed-uses.json').read_bytes())['reviews']
    mentions=0
    for paper in papers:
        pid=paper['paper_id'];raw=gzip.decompress((cache/(paper['pmcid']+'.xml.gz')).read_bytes())
        require(identity(raw)['sha256']==paper['xml_sha256'],'Frozen XML differs: '+pid)
        sources[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],**identity(raw))
        tree=ET.fromstring(raw);paras=list(collector.paragraphs(tree))
        hits=[p for p in paras if PATTERN.search(p['match_text'])]
        texts={p['text'] for p in hits};covered={n for n in tree.iter('p') if collector.words(n) in texts}
        for p in hits:
            key=(pid,p['paragraph_index']);sha=identity(p['text'].encode())['sha256']
            require(key in CONTEXTS and CONTEXTS[key]==sha,'New or changed Cluster-Buster source context: '+str(key))
            seen.add(key);mentions+=len(PATTERN.findall(p['match_text']))
            contexts.append(dict(paper_id=pid,paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=sha))
        def visit(node,path,inside=False):
            own=inside or node in covered
            for part,skip in [('text',own),('tail',inside)]:
                value=getattr(node,part) or ''
                if not skip and PATTERN.search(value):
                    require(pid in ROLES,'Previously uncatalogued Cluster-Buster context in '+pid)
                    outside.append(dict(paper_id=pid,xml_path=path,part=part,sha256=identity(value.encode())['sha256']))
            for key,value in node.attrib.items():
                if PATTERN.search(value):
                    require(pid in ROLES,'Previously uncatalogued Cluster-Buster source attribute in '+pid)
                    attributes.append(dict(paper_id=pid,xml_path=path,attribute=key,sha256=identity(value.encode())['sha256']))
            for i,child in enumerate(node):visit(child,path+'/'+child.tag+'['+str(i)+']',own)
        visit(tree,tree.tag)
        if pid not in ROLES:continue
        role=ROLES[pid];p=next(p for p in paras if p['paragraph_index']==role['index'])
        use=next(u for u in paper['tools'] if u['tool_id']=='clusterbuster')
        require(use['evidence_paragraph_index']==role['index'] and use['evidence_paragraph_sha256']==CONTEXTS[(pid,role['index'])]
            and use['version_reported_near_name'] is None,'Existing raw anchor/version changed: '+pid)
        support=[dict(paragraph_index=p['paragraph_index'],section=p['section'],paragraph_sha256=CONTEXTS[(pid,p['paragraph_index'])])
                 for p in hits if p['paragraph_index']!=role['index']]
        review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='clusterbuster',evidence_paragraph_sha256=use['evidence_paragraph_sha256'],
            use_summary=role['use_summary'],implementation_scope_note=role['implementation_scope_note'],supporting_evidence=support)
        collector.validate_supporting_evidence(paras,[review],{'clusterbuster':dict(pattern=r'\bCluster[- ]Buster\b')})
        old=[r for r in ledger if r['pmcid']==paper['pmcid'] and r['tool_id']=='clusterbuster']
        if pid=='P061':
            require(len(old)==1 and old[0]['use_summary']==role['use_summary'],'Existing P061 primary review differs')
            existing.append(old[0])
        else:
            require(not old,'Unexpected existing Cluster-Buster review: '+pid);reviews.append(review)
        anchors[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],paragraph_index=role['index'],paragraph_sha256=use['evidence_paragraph_sha256'],
            section=p['section'],supporting_evidence=support)
    require(len(sources)==250 and seen==set(CONTEXTS) and len(reviews)==2 and len(existing)==1,'Complete source/review population differs')
    return dict(schema_version=1,status='PASS_COMPLETE_FROZEN_CLUSTERBUSTER_SOURCE_ROLE_CENSUS',primary_sources=sources,
        software_paragraphs=contexts,remaining_text_contexts=outside,attribute_contexts=attributes,anchors=anchors,paper_roles=ROLES,
        proposed_new_reviews=reviews,existing_reviews_preserved=existing,
        counts=dict(papers=250,relevant_papers=3,paragraph_contexts=len(contexts),named_mentions=mentions,
            remaining_text_contexts=len(outside),attribute_contexts=len(attributes),new_primary_reviews=2,existing_primary_reviews_preserved=1),
        source_reviewers={name:identity((root/name).read_bytes()) for name in ['tools/literature/clusterbuster_source_audit.py',
            'tools/literature/collect_omics_review.py','tools/literature/catalog_fixed_cohort.py']},
        raw_primary_text_published=False,original_runtime_qualified=False,author_recipe_reproduced=False,catalog_modified=False,
        new_family_credit=0,whole_goal_complete=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--xml-cache',type=Path,required=True);parser.add_argument('--out',type=Path);parser.add_argument('--check',type=Path)
    args=parser.parse_args();require((args.out is None)!=(args.check is None),'Select a new output or a saved report')
    report=collect(args.root.resolve(),args.xml_cache.resolve())
    if args.out:
        with args.out.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    else:require(json.loads(args.check.read_bytes())==report,'Saved complete source census differs')
    print(json.dumps(dict(status=report['status'],counts=report['counts'])))
