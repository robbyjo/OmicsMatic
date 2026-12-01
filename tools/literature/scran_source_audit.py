"""Review scran roles in all 250 frozen primary XMLs without catalog credit.

Bibliographic superscripts are omitted only for name matching. Original text,
paragraph identities, selected anchors and raw version fields remain unchanged.
This script neither installs scran nor qualifies its runtime or author recipes.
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
PATTERN = re.compile(r'(?<![A-Za-z0-9_])scran(?![A-Za-z0-9_])', re.I)
PARAGRAPHS = {
    ('P051', 124): ('857cf8e06bcc599ecad70104b1605f092e4a93ca796c820fe89aacb180e6ec80',
                   'Patient-blocked modelGeneVar and getTopHVGs with FDR threshold0.05; logNormCounts belongs to scuttle.'),
    ('P051', 125): ('bec1846bfc12fadcd443b504d666855a1fd4ae383c015b25070715f0345b6857',
                   'buildSNNGraph using Jaccard weights and the PCA reduction; findMarkers direction up and Top ranking. Louvain is an igraph step.'),
    ('P082', 46): ('5e9d572ccc4d64c255b03e1fdbca7d06a5f658ad57f4a2f19052ebe17802e640',
                  'findMarkers pairwise two-sided Welch tests, a reported cell-type/group design, upregulated selection and reported FDR/effect thresholds; runtime interpretation remains unverified.'),
    ('P082', 64): ('ca44d238ba149b628e05398ce1a466404ae438b1e859861e914d481d3a0e16b9',
                  'Primary code-availability software census reports scran1.28.2 and links the author notebooks.'),
    ('P082', 71): ('ca44d238ba149b628e05398ce1a466404ae438b1e859861e914d481d3a0e16b9',
                  'Duplicated code-availability text in Associated Data; no extra paper-tool use.'),
    ('P087', 55): ('4d201852ee6fb2d5c94cfeda9bfc96bf4d2defcda8a7bcdd9bb67567022aa907',
                  'buildSNNGraph supplies cluster-similarity analysis; bluster modularity and manual annotation merges are separate steps.'),
}
ROLES = {
    'P051': dict(index=124, raw_version='1.34.0', reported_edition='1.34.0',
        use_summary='scran modelGeneVar models gene variance with patient blocking; getTopHVGs selects variable genes at FDR0.05. buildSNNGraph constructs a Jaccard-weighted graph from PCA, and findMarkers identifies upregulated cluster markers ranked with Top.',
        implementation_scope_note='logNormCounts normalization is attributed to scuttle, Louvain clustering to igraph and AUC scoring to AUCell. Preserve these package boundaries. Exact complete author inputs, graph/neighbour settings, marker-test defaults and historical runtime behavior require separate validation.'),
    'P082': dict(index=46, raw_version=None, reported_edition='1.28.2',
        use_summary='scran findMarkers identifies differentially expressed markers for structural-variant subclones. The paper describes pairwise two-sided Welch tests, a design containing cell type and structural-variant group, upregulated-marker selection and FDR/effect-size criteria.',
        implementation_scope_note='The primary code-availability text reports1.28.2; the selected Methods near-name version remains null. The described design argument, two-sided test/upregulated-selection interaction and literal log1(pFC) threshold notation require checking against that original release and author notebooks. Do not substitute a generic Welch test, silently repair the notation, or claim the author recipe executes.'),
    'P087': dict(index=55, raw_version='1.30.2', reported_edition='1.30.2',
        use_summary='scran buildSNNGraph supports comparison of cell-lineage cluster similarities during atlas annotation. The subsequent bluster modularity analysis informs manual merging into34 level2 and16 level1 groups.',
        implementation_scope_note='The primary text names scran1.30.2. Modularity is attributed to bluster and the merges are manual annotation steps, not scran normalization or an automatically reproduced atlas. Preserve the reported pariwiseModularity spelling as a source issue for separate follow-up.'),
}


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    definitions = {x['id']: x for x in json.loads((root / DATA / 'tool-inventory.json').read_bytes())}
    require(definitions['scran']['papers'] == list(ROLES), 'Original three-paper scran membership differs')
    sources, contexts, reviews, seen = {}, [], [], set()
    mentions = 0
    for paper in papers:
        pid = paper['paper_id']
        with gzip.open(cache / (paper['pmcid'] + '.xml.gz'), 'rb') as stream:
            raw = stream.read(16000001)
        require(len(raw) <= 16000000 and digest(raw) == paper['xml_sha256'], 'Complete original XML differs: ' + pid)
        tree = ET.fromstring(raw)
        require(any((n.text or '').strip().lower() == paper['doi'].lower()
                    for n in tree.findall('front/article-meta/article-id')), 'Primary DOI differs: ' + pid)
        paragraphs = list(collector.paragraphs(tree))
        texts = {p['text'] for p in paragraphs}
        covered = {n for n in tree.iter('p') if collector.words(n) in texts}
        paragraph_mentions = 0
        for paragraph in paragraphs:
            hits = PATTERN.findall(paragraph['match_text'])
            if not hits:
                continue
            key = (pid, paragraph['paragraph_index'])
            sha = digest(paragraph['text'].encode())
            require(key in PARAGRAPHS and PARAGRAPHS[key][0] == sha, 'Unreviewed scran paragraph: ' + str(key))
            contexts.append(dict(paper_id=pid, paragraph_index=key[1], section=paragraph['section'],
                                 paragraph_sha256=sha, classification=PARAGRAPHS[key][1]))
            paragraph_mentions += len(hits)
            seen.add(key)

        def visit(node, inside=False):
            own = inside or node in covered
            for part, skip in [('text', own), ('tail', inside)]:
                require(skip or not PATTERN.search(getattr(node, part) or ''),
                        'Unreviewed scran text outside selected paragraphs: ' + pid + ':' + node.tag + ':' + part)
            require(not any(PATTERN.search(value) for value in node.attrib.values()), 'Unreviewed scran attribute: ' + pid)
            for child in node:
                visit(child, own)

        visit(tree)
        require(len(PATTERN.findall(' '.join(tree.itertext()))) == paragraph_mentions,
                'Unreviewed scran mention spanning XML fragments: ' + pid)
        mentions += paragraph_mentions
        if pid in ROLES:
            role = ROLES[pid]
            use = [x for x in paper['tools'] if x['tool_id'] == 'scran']
            require(len(use) == 1 and use[0]['evidence_paragraph_index'] == role['index']
                    and use[0]['evidence_paragraph_sha256'] == PARAGRAPHS[(pid, role['index'])][0]
                    and use[0]['version_reported_near_name'] == role['raw_version'], 'Original scran anchor/raw edition differs: ' + pid)
            if pid == 'P082':
                availability = next(p for p in paragraphs if p['paragraph_index'] == 64)
                require(re.search(r'\bscran\s*\(1\.28\.2\)', availability['match_text']) is not None,
                        'Semantically reported primary edition cannot be inferred or substituted')
            support = [dict(paragraph_index=p['paragraph_index'], section=p['section'], paragraph_sha256=digest(p['text'].encode()))
                       for p in paragraphs if (pid, p['paragraph_index']) in PARAGRAPHS and p['paragraph_index'] != role['index']]
            review = dict(pmcid=paper['pmcid'], doi=paper['doi'], tool_id='scran',
                          evidence_paragraph_sha256=use[0]['evidence_paragraph_sha256'], use_summary=role['use_summary'],
                          implementation_scope_note=role['implementation_scope_note'], supporting_evidence=support)
            collector.validate_supporting_evidence(paragraphs, [review], {'scran': definitions['scran']})
            reviews.append(review)
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], bytes=len(raw), sha256=paper['xml_sha256'])
    require(len(sources) == 250 and seen == set(PARAGRAPHS) and len(reviews) == 3, 'Complete scran primary source population differs')
    return dict(schema_version=1, status='PASS_FROZEN_PRIMARY_XML_SCRAN_ROLE_CENSUS_ONLY', primary_sources=sources,
                software_paragraphs=contexts, proposed_reviews=reviews, paper_roles=ROLES,
                counts=dict(papers=250, genuine_paper_tool_uses=3, software_paragraphs=6, unique_software_paragraph_texts=5,
                            named_mentions=mentions, remaining_text_contexts=0, attribute_contexts=0),
                reviewer_sources={name: dict(bytes=len((root / name).read_bytes()), sha256=digest((root / name).read_bytes()))
                                  for name in ['tools/literature/scran_source_audit.py', 'tools/literature/collect_omics_review.py',
                                               'tools/literature/catalog_fixed_cohort.py']},
                runtime_installation_attempted=False, runtime_qualified=False, original_release_behavior_verified=False,
                author_recipes_reproduced=False, raw_primary_text_published=False, catalog_modified=False,
                catalog_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--xml-cache', type=Path, required=True)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--check', type=Path)
    args = parser.parse_args()
    require((args.out is None) != (args.check is None), 'Select a NEW report or an existing report to verify')
    result = collect(args.root.resolve(), args.xml_cache.resolve())
    if args.out:
        with args.out.open('xb') as stream:
            stream.write((json.dumps(result, indent=2, ensure_ascii=False) + '\n').encode())
    else:
        require(json.loads(args.check.read_bytes()) == result, 'Complete scran source-role report differs')
    print(json.dumps(dict(status=result['status'], counts=result['counts'], catalog_credit=0)))
