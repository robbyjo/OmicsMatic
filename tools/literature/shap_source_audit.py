"""Review SHAP, its genomic fork and separately named packages in all 250 frozen XMLs.

This publishes locators, hashes and paraphrases; complete primary text stays in
the original local cache. No runtime or author-recipe qualification is implied.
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
PATTERN = re.compile(r'\b(?:SHAP|DeepSHAP|DeepExplainer|TreeExplainer|LinearExplainer|kernelshap|shapmat)\b', re.I)
SHAP_PATTERN = r'(?<![A-Za-z0-9_])(?:(?-i:SHAP)(?!-hypetune)|(?i:DeepSHAP|DeepExplainer|TreeExplainer))(?![A-Za-z0-9_])'
CONTEXTS = {
    ('P003', 150): '8c27ac6634145aed8ca7a5182cd01a7504ac0f1613f8ebd1ea32cdaf528dc33e',
    ('P023', 68): '5d7318c478c9cc0be06fbca77c6bb63b332730112eeb1479e5bcb92f2da7df53',
    ('P023', 138): '6487d017a9a1bf8a46879526fa74aca108da0755dc80f9cbf643d2b11aa2ae01',
    ('P065', 6): '298b85d3367378ae8968f1bb38ae3cef4a6a11548de2e80a372923b9ae35a62b',
    ('P065', 40): '6452728f19b1b27afb43e96347d5ca3d28801a9b88c832ae9540e42b82a4f37f',
    ('P067', 24): 'bc013caacfe9f32ee15aad86f20b5e872f3ec08a46ce7ec6cedcd5bc377c39c4',
    ('P138', 24): '2ce4db0a09309130f4570ac3d8436fca2ca5e418d9d557648e9aa3e1fbf545bf',
    ('P148', 8): '2a46aa292ef17ccfb148847941eb822402159f61f13c6846ced0360865a253ca',
    ('P148', 11): 'a79dd9808b39853863607b6af1ce1a344742530b78d9396df44a9a9169bb4627',
    ('P148', 45): '2c52ffcc3ad2c3f657248b71c173416215419758a9b6c32213e37ebb15641079',
    ('P191', 20): '5236e4f599b8363313a88fa49600564c28f6541b4f697b946ecd92a5945c74f0',
    ('P191', 30): '6efcf0cadc385a83d6b2d5d84e5a05ec28b821afa47c324861c14c0d059effea',
    ('P191', 34): '49121361acc9500d5d0234b7c696f30ab442eedfa33bffc21b7465cf234e923c',
    ('P191', 35): '950d13ead999007b3c8550732c737c9348358bc72ea6c5027d128640b9c52aa0',
    ('P240', 9): 'd8151d14d16f5522aad9e807311bc47b7bff51ea6deea357f1d653752965a5e2',
}
SHAP_ROLES = {
    'P003': dict(index=150, provider='DeepExplainer/DeepSHAP; exact source edition unreported',
                use_summary='Computed nucleotide contribution scores with DeepExplainer/DeepSHAP for motif logos in Akita sequence-to-genome-folding analyses.',
                implementation_scope_note='FIMO motif scanning, bedtools intersections and sequence-mutagenesis experiments are separate. The paragraph does not specify the SHAP edition, background/reference construction or complete explainer call. A tree explainer cannot substitute for this neural-model operation.'),
    'P065': dict(index=40, provider='Python SHAP DeepExplainer; edition unreported',
                use_summary='Used DeepExplainer to attribute the chosen deep-model output class to nucleotides, initializing the explainer with250 randomly selected genomic regions.',
                implementation_scope_note='These are genomic reference regions, not evidence of the100 dinucleotide-shuffle recipe used in other papers. The exact SHAP/model environment is unreported. The26GB author code/model/data bundle is separately identified by its DOI; no author model or data were downloaded for native tree qualification.'),
    'P067': dict(index=24, provider='AvantiShri/shap genomic DeepExplainer fork; commit unreported',
                use_summary='Computed hypothetical nucleotide importance with the linked genomic DeepExplainer fork using100 dinucleotide-shuffled references per sequence, multiplied by one-hot sequence encodings and averaged across ten cross-validation folds.',
                implementation_scope_note='The paper links a modified deep_tf.py provider. Mainline TreeExplainer and ordinary linear SHAP are not equivalents. Preserve the shuffle/reference rule, hypothetical-to-observed projection, model selection and ten-fold averaging as distinct required operations; exact author fork commit is unreported.'),
    'P138': dict(index=24, provider='AvantiShri/shap genomic DeepExplainer fork; commit unreported',
                use_summary='Computed nucleotide contributions for forward-strand held-out summit-centered regions with100 dinucleotide-shuffled references, projected hypothetical scores through one-hot encodings and averaged six replicate/fold results per tissue.',
                implementation_scope_note='The linked genomic fork is a distinct provider. The six-result averaging and summit/strand selection cannot be borrowed from the ten-fold fly workflow. Exact author fork commit and model artefacts remain separate from native tree attribution.'),
    'P148': dict(index=45, provider='Python SHAP inside shapmat; SHAP edition unreported',
                use_summary='Used SHAP through shapmat to interpret a microbiome random-forest CRC classifier and subsequently cluster attribution-derived profiles into subtypes.',
                implementation_scope_note='The primary model-training paragraph reports sklearn1.2.2. The current unpinned shapmat source separately declares sklearn^1.3.0 and SHAP^0.42.1; it passes data=X to TreeExplainer and selects class index1. Preserve this provider discrepancy and do not infer the historical SHAP patch, background sampling or correctness/zero-feature filters. Tree-path-dependent native attribution is an explicit user selection; it does not reproduce the wrapper background game, PCA, k-means or author subtypes.'),
    'P191': dict(index=20, provider='R kernelshap; generic SHAP method mention',
                use_summary='Computed model-risk Shapley values with R kernelshap using500 sampled test participants and250 sampled training-background participants, preserving ancestry proportions or using ancestry-specific subsets; summarized mean absolute values per feature.',
                implementation_scope_note='This paragraph establishes R kernelshap rather than the Python SHAP package. Baseline is the mean model-predicted risk; do not force it to equal observed prevalence. The exact kernelshap edition, fitted models and coalition/sampling settings are unreported. Native tree attribution is not a replacement.'),
    'P240': dict(index=9, provider='Python SHAP TreeExplainer; edition/background options unreported',
                use_summary='Used TreeExplainer for feature attribution in random-forest biobank-enrolment models after ten-fold evaluation and recursive feature elimination of5,10 or15 predictors; the five-feature model was the usual downstream choice.',
                implementation_scope_note='The SHAP and sklearn patches, explicit background and perturbation mode are not specified. Native prepared-tree path-dependent SHAP is separately qualified with an explicit source profile, not an inferred author recipe. Cohort downsampling, training/RFE and later genetic reweighting remain separate.'),
}
NAMED = {
    'shapmat': dict(paper='P148', index=45, name='SHAPMAT',
                    pattern=r'(?<![A-Za-z0-9_])(?i:shapmat)(?![A-Za-z0-9_])',
                    role='Microbiome random-forest attribution and subtype workflow',
                    use_summary='Used the shapmat Python workflow for SHAP-based microbiome random-forest interpretation and subsequent CRC subtype identification.',
                    implementation_scope_note='This is a separately named MIT-licensed wrapper. Its current source uses TreeExplainer with data=X, binary class index1, optional correct-prediction/zero-feature filtering, PCA and k-means. The article does not pin the wrapper commit. Current dependency constraints differ from the reported sklearn1.2.2; do not silently substitute or credit the whole wrapper from a tree-attribution component.'),
    'kernelshap': dict(paper='P191', index=20, name='kernelshap',
                       pattern=r'(?<![A-Za-z0-9_])kernelshap(?![A-Za-z0-9_])',
                       role='Model-agnostic Shapley attribution for predicted disease risk',
                       use_summary=SHAP_ROLES['P191']['use_summary'], implementation_scope_note=SHAP_ROLES['P191']['implementation_scope_note']),
    'shap-hypetune': dict(paper='P023', index=68, name='shap-hypetune',
                          pattern=r'(?<![A-Za-z0-9_])shap-hypetune(?![A-Za-z0-9_])',
                          role='SHAP-ranked recursive feature elimination for XGBoost',
                          use_summary='Used BoostRFE from shap-hypetune to select features for XGBoost predictions of the sign and magnitude of loss-of-function gene effects before GeneBayes inference.',
                          implementation_scope_note='This is named feature-selection software, not a standalone SHAP feature-attribution call. Its edition and full training/search configuration are unreported. XGBoost prediction and GeneBayes effect estimation are separate scientific steps; no execution is established by this source review.'),
}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def require(value, message):
    if not value:
        raise ValueError(message)


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    sources, contexts, outside, attributes, reviews, anchors = {}, [], [], [], [], {}
    seen, named_mentions = set(), 0
    for paper in papers:
        pid = paper['paper_id']
        with gzip.open(cache / (paper['pmcid'] + '.xml.gz'), 'rb') as stream:
            raw = stream.read(16000001)
        require(len(raw) <= 16000000 and digest(raw) == paper['xml_sha256'], 'Complete frozen source differs: ' + pid)
        tree = ET.fromstring(raw)
        require(any((node.text or '').strip().lower() == paper['doi'].lower()
                    for node in tree.findall('front/article-meta/article-id')), 'Primary DOI differs: ' + pid)
        paras = list(collector.paragraphs(tree))
        texts = {p['text'] for p in paras}
        covered = {node for node in tree.iter('p') if collector.words(node) in texts}
        for p in paras:
            if not PATTERN.search(p['match_text']):
                continue
            key = pid, p['paragraph_index']
            sha = digest(p['text'].encode())
            require(CONTEXTS.get(key) == sha, 'Unreviewed SHAP/provider paragraph: ' + str(key))
            seen.add(key)
            named_mentions += len(PATTERN.findall(p['match_text']))
            contexts.append(dict(paper_id=pid, paragraph_index=key[1], section=p['section'], paragraph_sha256=sha,
                                 context_kind='primary-method' if 'method' in p['section'].lower() else 'supporting-source-context'))
        def visit(node, path, inside=False):
            own = inside or node in covered
            for part, skip in [('text', own), ('tail', inside)]:
                value = getattr(node, part) or ''
                if not skip and PATTERN.search(value):
                    require(pid in set(SHAP_ROLES) | {'P023'}, 'New paper in remaining SHAP text: ' + pid)
                    outside.append(dict(paper_id=pid, xml_path=path, part=part, sha256=digest(value.encode()),
                                        context_kind='title/citation/supporting-context; no additional operation credit'))
            for key, value in node.attrib.items():
                if PATTERN.search(value):
                    require(pid in set(SHAP_ROLES) | {'P023'}, 'New paper in SHAP source attributes: ' + pid)
                    attributes.append(dict(paper_id=pid, xml_path=path, attribute=key, sha256=digest(value.encode()),
                                           context_kind='source-link/attribute; no additional operation credit'))
            for i, child in enumerate(node):
                visit(child, path + '/' + child.tag + '[' + str(i) + ']', own)
        visit(tree, tree.tag)
        wanted = [('shap', SHAP_ROLES[pid])] if pid in SHAP_ROLES else []
        wanted += [(tool, role) for tool, role in NAMED.items() if role['paper'] == pid]
        for tool, role in wanted:
            p = next(p for p in paras if p['paragraph_index'] == role['index'])
            sha = digest(p['text'].encode())
            require(sha == CONTEXTS[(pid, role['index'])], 'Exact role source differs')
            support = [dict(paragraph_index=c['paragraph_index'], section=c['section'], paragraph_sha256=c['paragraph_sha256'])
                       for c in contexts if c['paper_id'] == pid and c['paragraph_index'] != role['index']]
            anchor = dict(paragraph_index=role['index'], section=p['section'], paragraph_sha256=sha)
            if tool in ['kernelshap', 'shapmat']:
                pattern = NAMED[tool]['pattern']
                for pointer in support:
                    supporting = next(x for x in paras if x['paragraph_index'] == pointer['paragraph_index'])
                    if not re.search(pattern, supporting['match_text'], re.I):
                        pointer.update(evidence_role='method-details', named_anchor=anchor, shared_terms=['SHAP'],
                                       relation_note='Attribution results support the workflow named in the Methods anchor; no second package attribution is inferred.')
            if pid == 'P148':
                training = next(p for p in paras if p['paragraph_index'] == 44)
                require(digest(training['text'].encode()) == 'ff3a3d1082f557e0da8fed3a326804507914e67bdd86eda963e6d514f360c971', 'Reported classifier source differs')
                support.append(dict(paragraph_index=44, section=training['section'], paragraph_sha256=digest(training['text'].encode()),
                                    evidence_role='method-details', named_anchor=anchor, shared_terms=['random forest'],
                                    relation_note='The immediately preceding classifier-training paragraph describes the same random forest explained in the named Methods anchor and reports sklearn1.2.2.'))
            if tool == 'shap' and pid in ['P065', 'P148', 'P191']:
                old = next(u for u in paper['tools'] if u['tool_id'] == 'shap')
                require(old['evidence_paragraph_index'] == role['index'] and old['evidence_paragraph_sha256'] == sha
                        and old['version_reported_near_name'] is None, 'Original anchor/raw edition must remain unchanged')
            reviews.append(dict(pmcid=paper['pmcid'], doi=paper['doi'], tool_id=tool,
                                evidence_paragraph_sha256=sha, use_summary=role['use_summary'],
                                implementation_scope_note=role['implementation_scope_note'], supporting_evidence=support))
            registry = {'shap': dict(pattern=SHAP_PATTERN)}
            registry.update({name: dict(pattern=value['pattern']) for name, value in NAMED.items()})
            require(re.search(registry[tool]['pattern'], p['match_text'], re.I), 'Role anchor must name its exact tool/provider')
            collector.validate_supporting_evidence(paras, [reviews[-1]], registry)
            anchors[pid + '/' + tool] = dict(paper_id=pid, pmcid=paper['pmcid'], doi=paper['doi'], paragraph_index=role['index'],
                                            paragraph_sha256=sha, section=p['section'])
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], bytes=len(raw), sha256=paper['xml_sha256'])
    require(len(sources) == 250 and seen == set(CONTEXTS) and len(reviews) == 10, 'Whole source population differs')
    return dict(schema_version=1, status='PASS_COMPLETE_FROZEN_SHAP_AND_NAMED_PROVIDER_ROLE_CENSUS', primary_sources=sources,
                software_paragraphs=contexts, remaining_text_contexts=outside, attribute_contexts=attributes,
                paper_roles=SHAP_ROLES, separately_named_packages=NAMED, proposed_reviews=reviews, anchors=anchors,
                counts=dict(papers=250, relevant_papers=8, shap_method_papers=7, python_or_genomic_shap_papers=6,
                            r_kernelshap_method_papers=1, separately_named_packages=3, proposed_reviews=10,
                            recovered_shap_observations=4, paragraph_contexts=15, named_mentions=named_mentions,
                            remaining_text_contexts=len(outside), attribute_contexts=len(attributes)),
                source_reviewers={name: dict(bytes=(root/name).stat().st_size, sha256=digest((root/name).read_bytes()))
                                  for name in ['tools/literature/shap_source_audit.py', 'tools/literature/collect_omics_review.py',
                                               'tools/literature/catalog_fixed_cohort.py']},
                raw_primary_text_published=False, author_recipes_reproduced=False, original_runtimes_qualified=False,
                catalog_modified=False, new_family_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--xml-cache', type=Path, required=True)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--check', type=Path)
    args = parser.parse_args()
    require((args.out is None) != (args.check is None), 'Select a new report or a saved report to verify')
    report = collect(args.root.resolve(), args.xml_cache.resolve())
    if args.out:
        with args.out.open('x', encoding='utf8', newline='\n') as stream:
            json.dump(report, stream, indent=2, ensure_ascii=False)
            stream.write('\n')
    else:
        require(json.loads(args.check.read_bytes()) == report, 'Saved complete source census differs')
    print(json.dumps(dict(status=report['status'], counts=report['counts'])))
