"""Replay the full fixed primary cohort for GWAMA models and distinct downstream roles.

This census depends on raw primary anchors, not the mutable semantic-review
ledger. Its three candidate reviews can be checked before or after admission.
It does not award runtime, implementation-family or whole-paper credit.
"""
import argparse
import copy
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
PATTERN = re.compile(r'(?<![A-Za-z0-9_])GWAMA(?![A-Za-z0-9_])', re.I)
CONTEXTS = {
    ('P074', 38): '3cbbfab2f9015095347d6557f098f338b36571dd5e1252cb54a2fa6baa0e21dd',
    ('P074', 68): '002257e696ef36f9d35543759534a5477765d35d67c2b0d8ce1f35a3b2b0a4a7',
    ('P074', 76): '002257e696ef36f9d35543759534a5477765d35d67c2b0d8ce1f35a3b2b0a4a7',
    ('P105', 41): '53c8275eca16c182893cc6465c6ab8eae55c45a7e263ff4869f500bda9b2f35f',
    ('P128', 37): 'd5828c24dba3959de3495f19672bffca551b5215e60b64e52e7e954598f638eb',
    ('P128', 41): 'd9f70f6285f82bad7f3917c75ba55ae4e0501177bfd7bfa6e3343cef8cb6d832',
    ('P128', 43): 'b2ce9d3e449bc1570ade5a2c89eeb0c8ffcc8f2bd4e4128a26ed67715af061de'}
ROLES = {
 'P074': dict(index=38, reported_version='2.2.2', reported_model='fixed-effects inverse-variance; random-effects sensitivity for heterogeneous lead variants',
    reported_se_adjustment='Multiply each study SE by sqrt(LDSC intercept) only when the intercept exceeds1.',
    reported_postfilters='For MAF>=0.001 exclude variants present in only one study; for MAF<0.001 exclude variants present in three or fewer studies.',
    reported_heterogeneity_sensitivity='Lead variants with heterogeneity q value <0.05/261; paper prints0.0002.',
    reported_strata='Multi-ancestry, ancestry-stratified and sex-stratified analyses; combine all sex-stratified X-chromosome results.',
    reported_command_options=None,
    use_summary='Combined GWAS summaries with GWAMA2.2.2 fixed-effects inverse-variance meta-analysis after study-specific LDSC-intercept SE inflation; used random effects as sensitivity analysis for heterogeneous lead variants, with separate ancestry/sex strata and MAF-by-study-count postfilters.',
    implementation_scope_note='LDSC-intercept SE inflation is separate from GWAMA genomic-control flags. Preserve the MAF0.001 boundary, the single-study versus <=3-study exclusions and the literal0.05/261 sensitivity rule. Exact author commands, input strata, aggregate MAF construction, QC, lead selection and sex interaction require explicit inputs/settings; no default or biological replication is inferred.'),
 'P105': dict(index=41, reported_version=None, reported_model='random effects; estimator and command options not reported',
    reported_distinct_fixed_effects_provider='METAL', reported_replication_rule='Same-direction nominal replication P<0.05 in at least two replication GWASs.',
    reported_command_options=None,
    use_summary='Used the GWAMA random-effects model to evaluate heterogeneity in discovery/replication GWAS meta-analysis; METAL supplied the separately described fixed-effects inverse-variance combination and Cochran Q assessment.',
    implementation_scope_note='The GWAMA edition, exact random-effects estimator and command settings are unreported. Keep METAL fixed-effects results and the at-least-two-study directional replication rule distinct. Selecting an explicit GWAMA runtime for new analyses does not resolve the historical edition or reproduce the author replication procedure.'),
 'P128': dict(index=37, reported_version='2.1', reported_model=None, reported_command_options=None,
    reported_contexts=['Combine the relatively small Japanese and South Korean GWASs before PRS construction.',
        'Combine EADB and FinnGen European summaries to provide one European dataset to PRS-CSx.',
        'Combine summary statistics in the meta-analysis PRS strategy before PRSice2/LDPred2.'],
    use_summary='Used GWAMA2.1 to combine Japanese/South Korean GWASs, to combine EADB/FinnGen European summaries for PRS-CSx, and for the summary-statistic meta-analysis PRS strategy before PRSice2/LDPred2.',
    implementation_scope_note='The three contexts share a reported GWAMA2.1 label; their fixed/random models, weighting details, allele policies and commands are unreported. Keep ancestry/dataset membership and no-overlap requirements explicit. Current2.2.2 source has a stale2.1 analysis-log string, which does not establish an authentic historical2.1 runtime. PRS construction, scaling, APOE exclusion and weighted score summation are separate downstream procedures.')}


def require(value, message):
    if not value:
        raise ValueError(message)


def identity(raw):
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    sources, contexts, outside, attributes, anchors, reviews = {}, [], [], [], {}, []
    seen = set(); mentions = 0
    for paper in papers:
        pid = paper['paper_id']
        raw = gzip.decompress((cache / (paper['pmcid'] + '.xml.gz')).read_bytes())
        require(identity(raw)['sha256'] == paper['xml_sha256'], 'Frozen XML changed: ' + pid)
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], **identity(raw))
        tree = ET.fromstring(raw); paras = list(collector.paragraphs(tree))
        hits = [p for p in paras if PATTERN.search(p['match_text'])]
        texts = {p['text'] for p in hits}
        covered = {n for n in tree.iter('p') if collector.words(n) in texts}
        for p in hits:
            key = (pid, p['paragraph_index']); sha = identity(p['text'].encode())['sha256']
            require(key in CONTEXTS and CONTEXTS[key] == sha, 'New/changed GWAMA context: ' + str(key))
            seen.add(key); mentions += len(PATTERN.findall(p['match_text']))
            contexts.append(dict(paper_id=pid, paragraph_index=p['paragraph_index'], section=p['section'], paragraph_sha256=sha))
        def visit(node, path, inside=False):
            own = inside or node in covered
            for part, skip in [('text', own), ('tail', inside)]:
                value = getattr(node, part) or ''
                if not skip and PATTERN.search(value):
                    require(pid in ROLES, 'Previously uncatalogued GWAMA text: ' + pid)
                    outside.append(dict(paper_id=pid, xml_path=path, part=part, sha256=identity(value.encode())['sha256']))
            for key, value in node.attrib.items():
                if PATTERN.search(value):
                    require(pid in ROLES, 'Previously uncatalogued GWAMA attribute: ' + pid)
                    attributes.append(dict(paper_id=pid, xml_path=path, attribute=key, sha256=identity(value.encode())['sha256']))
            for i, child in enumerate(node):
                visit(child, path + '/' + child.tag + '[' + str(i) + ']', own)
        visit(tree, tree.tag)
        if pid not in ROLES:
            continue
        role = ROLES[pid]
        use = next(u for u in paper['tools'] if u['tool_id'] == 'gwama')
        p = next(p for p in hits if p['paragraph_index'] == role['index'])
        require(use['evidence_paragraph_index'] == role['index'] and use['evidence_paragraph_sha256'] == CONTEXTS[(pid, role['index'])]
            and use['version_reported_near_name'] == role['reported_version'], 'Raw primary anchor/edition changed: ' + pid)
        support = [dict(paragraph_index=x['paragraph_index'], section=x['section'], paragraph_sha256=CONTEXTS[(pid, x['paragraph_index'])])
                   for x in hits if x['paragraph_index'] != role['index']]
        review = dict(pmcid=paper['pmcid'], doi=paper['doi'], tool_id='gwama', evidence_paragraph_sha256=use['evidence_paragraph_sha256'],
            use_summary=role['use_summary'], implementation_scope_note=role['implementation_scope_note'], supporting_evidence=support)
        collector.validate_supporting_evidence(paras, [review], {'gwama': dict(pattern=r'\bGWAMA\b')})
        reviews.append(review)
        anchors[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], paragraph_index=role['index'], paragraph_sha256=use['evidence_paragraph_sha256'],
            section=p['section'], supporting_evidence=support)
    require(len(sources) == 250 and seen == set(CONTEXTS) and len(reviews) == 3, 'Complete primary population required')
    return dict(schema_version=1, status='PASS_COMPLETE_FROZEN_GWAMA_SOURCE_ROLE_CENSUS', primary_sources=sources,
        named_paragraphs=contexts, remaining_text_contexts=outside, attribute_contexts=attributes, anchors=anchors,
        paper_roles=ROLES, primary_review_candidates=reviews,
        counts=dict(papers=250, relevant_papers=3, paragraph_contexts=len(contexts), named_mentions=mentions,
            remaining_text_contexts=len(outside), attribute_contexts=len(attributes), primary_review_candidates=3),
        source_reviewers={n: identity((root / n).read_bytes()) for n in ['tools/literature/gwama_source_audit.py',
            'tools/literature/collect_omics_review.py', 'tools/literature/catalog_fixed_cohort.py']},
        review_ledger_read_or_modified=False, raw_primary_text_published=False, original_runtime_qualified=False,
        historical_gwama21_reproduced=False, author_recipe_reproduced=False, catalog_modified=False, new_family_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT); parser.add_argument('--xml-cache', type=Path, required=True)
    parser.add_argument('--out', type=Path); parser.add_argument('--check', type=Path)
    args = parser.parse_args(); require((args.out is None) != (args.check is None), 'Choose a new output or existing report')
    report = collect(args.root.resolve(), args.xml_cache.resolve())
    if args.out:
        with args.out.open('x', encoding='utf8', newline='\n') as stream:
            stream.write(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
    else:
        require(json.loads(args.check.read_bytes()) == report, 'Saved complete source census differs')
    print(json.dumps(dict(status=report['status'], counts=report['counts'])))
