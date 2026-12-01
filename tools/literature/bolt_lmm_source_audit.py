"""Replay all 250 frozen primary articles for BOLT-LMM roles and version provenance.

This reads primary XML, never the mutable semantic-review ledger. Availability
lists and BOLT-REML are distinct from demonstrated BOLT-LMM association use.
Candidate reviews earn no implementation, runtime or whole-paper credit.
"""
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
PATTERN = re.compile(r'(?<![A-Za-z0-9_])BOLT[ -]LMM(?![A-Za-z0-9_])', re.I)
CONTEXTS = {
    ('P116', 29): 'fd6be8a23e2de49b77884bb68d1beee68efa7de442f601863283d10f97e32855',
    ('P116', 45): 'e04f92478c2e47e2c6da4c3596f501548430be08f2f659df572d9b934a71a1c6',
    ('P116', 51): 'e04f92478c2e47e2c6da4c3596f501548430be08f2f659df572d9b934a71a1c6',
    ('P132', 55): '6766a60766ef870fed40a4511035e87930e9c815d9c1dcaac23b246e73950517',
    ('P132', 59): '977a746bcbd3c27810e54c153601187a7229e4125978bfc8bc5a7ec4c97ec480',
    ('P136', 33): '3b9364fb1e175bd8db5c904f4e9c5a2be1f39210ada6331b4fed1a5790ec35cf',
    ('P136', 34): 'cbdc12541bc138ce4ea4812469c662e1c3189e12fc3ead2abb024664284b0e42',
    ('P149', 63): '8c072952e3715972bb354ae4fa3e2a7d0340039acf7dad748ca1dd61fa594a19',
    ('P149', 70): '8c072952e3715972bb354ae4fa3e2a7d0340039acf7dad748ca1dd61fa594a19',
    ('P204', 45): 'd58f7cfe97e0e331c362c5999d96925edb89f3eb39bf65d89b6bdddfcb469671',
}
OTHER_CONTEXTS = {'P149': 'availability-only; no primary-use credit',
    'P204': 'listed as one of several available prerequisite tools; actual BOLT use not established'}
ROLES = {
    'P116': dict(index=29, reported_version='2.1', version_support_indices=[45, 51],
        reported_model='linear mixed regression; exact flags and prior choice unreported',
        reported_trait_scope='92 quantitative traits in DAC',
        reported_preparation='Rank inverse-normal transform separately by sex, then age adjustment using a generalized additive model.',
        use_summary='Used BOLT-LMM to associate sequence variants with 92 DAC quantitative traits after sex-specific rank inverse-normal transformation and generalized-additive-model age adjustment; the supporting software list reports version2.1.',
        implementation_scope_note='The primary Methods anchor does not report a version; version2.1 comes from the supporting Code availability list and its duplicate. Preserve the raw null near-name edition. Exact model flags, genotype format, covariates beyond the stated preparation and author inputs are unreported. Do not attribute a disease case-control analysis, phenotype transformation or age GAM to the BOLT executable.'),
    'P132': dict(index=55, reported_version=None, version_support_indices=[],
        reported_model='quantitative-trait linear mixed model; additive transcript-abundance association; exact flags unreported',
        reported_trait_scope='Quantitative hematological parameters and leukocyte telomere length; in-house RNA abundance.',
        reported_molecular_qtl_populations=dict(whole_blood=17848, t_cells=822, b_cells=758, monocytes=899),
        reported_molecular_qtl_covariates='Sequence-artifact estimates, demographics, blood-cell counts and 100 LOCO expression principal components.',
        reported_cis_rule='Most significant variant within1Mb of the gene.',
        distinct_operations=['Barcode-CH binary logistic regression', 'Public eQTL/sQTL database screening',
            'STAR alignment and kallisto abundance estimation', 'Cross-cohort fixed-effects meta-analysis and conditional analysis'],
        use_summary='Used BOLT-LMM for quantitative hematological traits and leukocyte telomere length, and for additive associations between genetic variants and in-house transcript abundances in blood and three cell populations. RNA analyses adjusted for sequencing, demographic and cell-count factors and100 LOCO expression PCs; top cis-eQTLs were the strongest associations within1Mb.',
        implementation_scope_note='The BOLT edition and exact flags are unreported. Barcode-CH case-control testing used a separately described logistic model. The RNA section title mentions sQTLs but does not establish that BOLT performed every splicing analysis. Keep public-database screening, STAR/kallisto preparation, gene-specific cis boundaries, LOCO expression covariate construction and downstream meta-analysis separate. Selecting a version for new analyses does not resolve the historical edition.'),
    'P136': dict(index=33, reported_version='2.3.4', version_support_indices=[34],
        reported_model='Per-cohort quantitative single-variant BOLT-LMM association; exact prior/flags unreported.',
        reported_covariates='No additional BOLT covariates after upstream phenotype residualization and inverse-rank normalization.',
        reported_preparation='Mean plus/minus4SD filtering; trait-specific medication corrections/exclusions; residualization using age, sex, PCs1-10 and cohort-specific disease/prefecture factors; inverse-rank normalization.',
        reported_failure='For nonconvergence, separately use PLINK2 linear regression after excluding related participants with PI_HAT>0.25.',
        reported_x='Male/female analyses separately, then METAL fixed-effects inverse-variance meta-analysis.',
        reported_postmeta='Exclude overallMAF<0.001 or heterogeneityP<1e-6.',
        use_summary='Used BOLT-LMM2.3.4 for per-cohort quantitative single-variant association after covariate residualization and inverse-rank normalization, without additional BOLT covariates. Nonconvergent models used a separately reported unrelated-sample PLINK2 regression fallback; sex-specific X results and cohorts were combined using METAL.',
        implementation_scope_note='Version2.3.4 is in the supporting association paragraph, not the selected primary normalization anchor; preserve the raw null near-name edition. Exact BOLT prior/flags are unreported. Preserve failed BOLT attempts and explicit PLINK2 fallback provenance; never silently change algorithms. Phenotype medication/QC rules, covariate preparation, relatedness exclusion, sex stratification, METAL and post-meta MAF/heterogeneity filters remain separate operations.'),
}


def require(value, message):
    if not value:
        raise ValueError(message)


def identity(raw):
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    sources, contexts, outside, attributes, anchors, reviews = {}, [], [], [], {}, []
    seen = set()
    mentions = 0
    for paper in papers:
        pid = paper['paper_id']
        raw = gzip.decompress((cache / (paper['pmcid'] + '.xml.gz')).read_bytes())
        require(identity(raw)['sha256'] == paper['xml_sha256'], 'Frozen XML changed: ' + pid)
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], **identity(raw))
        tree = ET.fromstring(raw)
        paras = list(collector.paragraphs(tree))
        hits = [p for p in paras if PATTERN.search(p['match_text'])]
        texts = {p['text'] for p in hits}
        covered = {n for n in tree.iter('p') if collector.words(n) in texts}
        for p in hits:
            key = (pid, p['paragraph_index'])
            sha = identity(p['text'].encode())['sha256']
            require(CONTEXTS.get(key) == sha, 'New/changed BOLT-LMM context: ' + str(key))
            seen.add(key)
            mentions += len(PATTERN.findall(p['match_text']))
            contexts.append(dict(paper_id=pid, paragraph_index=p['paragraph_index'], section=p['section'],
                paragraph_sha256=sha, disposition='association-role-review' if pid in ROLES else OTHER_CONTEXTS[pid]))

        def visit(node, path, inside=False):
            own = inside or node in covered
            for part, skip in [('text', own), ('tail', inside)]:
                value = getattr(node, part) or ''
                if not skip and PATTERN.search(value):
                    outside.append(dict(paper_id=pid, xml_path=path, part=part, sha256=identity(value.encode())['sha256']))
            for key, value in node.attrib.items():
                if PATTERN.search(value):
                    attributes.append(dict(paper_id=pid, xml_path=path, attribute=key, sha256=identity(value.encode())['sha256']))
            for i, child in enumerate(node):
                visit(child, path + '/' + child.tag + '[' + str(i) + ']', own)
        visit(tree, tree.tag)
        if pid not in ROLES:
            require(not any(u['tool_id'] == 'bolt-lmm' for u in paper['tools']), 'New uncensused primary BOLT-LMM use: ' + pid)
            continue
        role = ROLES[pid]
        use = next(u for u in paper['tools'] if u['tool_id'] == 'bolt-lmm')
        p = next(p for p in hits if p['paragraph_index'] == role['index'])
        require(use['evidence_paragraph_index'] == role['index']
            and use['evidence_paragraph_sha256'] == CONTEXTS[(pid, role['index'])]
            and use['version_reported_near_name'] is None, 'Raw primary anchor/near-name edition changed: ' + pid)
        support = [dict(paragraph_index=x['paragraph_index'], section=x['section'], paragraph_sha256=CONTEXTS[(pid, x['paragraph_index'])])
                   for x in hits if x['paragraph_index'] != role['index']]
        review = dict(pmcid=paper['pmcid'], doi=paper['doi'], tool_id='bolt-lmm', evidence_paragraph_sha256=use['evidence_paragraph_sha256'],
            use_summary=role['use_summary'], implementation_scope_note=role['implementation_scope_note'], supporting_evidence=support)
        collector.validate_supporting_evidence(paras, [review], {'bolt-lmm': dict(pattern=PATTERN.pattern)})
        reviews.append(review)
        anchors[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], paragraph_index=role['index'], paragraph_sha256=use['evidence_paragraph_sha256'],
            section=p['section'], raw_version_reported_near_name=None, semantic_reported_version=role['reported_version'],
            version_support_indices=role['version_support_indices'], supporting_evidence=support)
    require(len(sources) == 250 and seen == set(CONTEXTS) and len(reviews) == 3, 'Complete frozen primary population required')
    require(not outside and not attributes, 'Additional BOLT-LMM text/attribute contexts need review')
    return dict(schema_version=1, status='PASS_COMPLETE_FROZEN_BOLT_LMM_SOURCE_ROLE_CENSUS', primary_sources=sources,
        named_paragraphs=contexts, remaining_text_contexts=outside, attribute_contexts=attributes, anchors=anchors,
        paper_roles=ROLES, primary_review_candidates=reviews,
        counts=dict(papers=250, relevant_primary_use_papers=3, availability_only_papers=1, alternative_tool_listing_papers=1, paragraph_contexts=len(contexts),
            named_mentions=mentions, remaining_text_contexts=len(outside), attribute_contexts=len(attributes), primary_review_candidates=3),
        source_reviewers={n: identity((root / n).read_bytes()) for n in ['tools/literature/bolt_lmm_source_audit.py',
            'tools/literature/collect_omics_review.py', 'tools/literature/catalog_fixed_cohort.py']},
        bolt_reml_is_distinct=True, review_ledger_read_or_modified=False, raw_primary_text_published=False,
        original_runtime_qualified=False, author_recipe_reproduced=False, catalog_modified=False, new_family_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--xml-cache', type=Path, required=True)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--check', type=Path)
    args = parser.parse_args()
    require((args.out is None) != (args.check is None), 'Choose a new output or existing report')
    report = collect(args.root.resolve(), args.xml_cache.resolve())
    if args.out:
        with args.out.open('x', encoding='utf8', newline='\n') as stream:
            stream.write(json.dumps(report, indent=2, ensure_ascii=False) + '\n')
    else:
        require(json.loads(args.check.read_bytes()) == report, 'Saved complete source census differs')
    print(json.dumps(dict(status=report['status'], counts=report['counts'])))
