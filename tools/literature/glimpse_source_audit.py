"""Review every GLIMPSE named context in all 250 frozen primary XMLs.

This source census admits no runtime or implementation credit. Author-reported
generations, the primary code-availability edition and raw extractor fields are
separate. Article text is never written to the public report.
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
PATTERN = re.compile(r'(?<![A-Za-z])GLIMPSE(?:2)?(?![A-Za-z])', re.I)
ROLES = {
    'P071': dict(index=25, sha256='b187c6b281e4cfc2158c16c8ee54b2f51eedff0f6f9416e550c282b18b66d49e',
        generation='GLIMPSE2', edition=None,
        use_summary='Imputed low-coverage ancient genomes with GLIMPSE2 before separate ancIBD inference, using the 1000 Genomes Phase 3 panel and explicit mapping/base quality thresholds of 30. Genomes entering imputation had coverage above 0.5x; later IBD interpretation distinguished pairs above 1x from lower-confidence pairs involving 0.5-1x coverage.',
        implementation_scope_note='The primary text identifies GLIMPSE2 but no patch release. Preserve the reported mapping/base quality settings and reference-panel generation. Coverage inclusion, chromosome merging, ancIBD genotype-posterior/segment thresholds and kinship interpretation are distinct stages; an imputation adapter must not silently impose them or assign an author patch version. Exact author execution and biological reproduction remain open.'),
    'P078': dict(index=30, sha256='0ec6b3831cb416078fa65539876680673549f4d3ac1d29c3e4e32ecbbfb5d13c',
        generation='GLIMPSE1', edition='1.1.1',
        use_summary='Used GLIMPSE imputation/phasing of low-coverage ancient DNA against modern 1000 Genomes haplotypes to supply phased GT and unphased GP to ancIBD. The primary code-availability section explicitly lists GLIMPSE 1.1.1. Separate downstream work approximated haplotype dosages from GT/GP and converted VCF to HDF5 with scikit-allel 1.2.1.',
        implementation_scope_note='Version 1.1.1 comes from the primary code-availability section, not the selected Methods paragraph or a repaired near-name extraction. Preserve its null raw version field. The seven named paragraphs include preprocessing, prior-work comparison, input/output interpretation, downstream probability approximations and transport; they represent one paper-tool use. Supplementary Note 3 corroborates the generation and describes upstream bcftools calling at all 1000 Genomes biallelic SNPs before the downstream 1240k selection. Exact complete author commands, historical panel/input identities, model accuracy and whole-paper reproduction remain separate.'),
    'P092': dict(index=51, sha256='1d14040434dc11ee0f9c3f474554e1f94676a4c1af69375d80c41dd359e36739',
        generation='GLIMPSE2', edition=None,
        use_summary='Used GLIMPSE2 and Eagle for individual-level genotype imputation from single-cell ATAC-seq reads, referring to a supplementary note for the complete pipeline and quality control.',
        implementation_scope_note='The primary paragraph reports the GLIMPSE2 generation but no patch release, reference release, quality thresholds or complete division/order of work with Eagle. Keep the joint attribution and do not infer that one adapter supplies both algorithms or the complete single-cell pipeline. The supplementary recipe, exact author environment and biological reproduction remain open.')
}
PARAGRAPHS = {
    ('P071', 25): ('b187c6b281e4cfc2158c16c8ee54b2f51eedff0f6f9416e550c282b18b66d49e', 'imputation before independent IBD/kinship analysis'),
    ('P078', 2): ('fe1ac789795824cf67cea0d18bb0d4473613e0230b4d26ac56324ae605e74187', 'workflow overview; GLIMPSE precedes the ancIBD model'),
    ('P078', 4): ('8cb1cf300ef0b5acf5f8b1c3c99f48f3f37b2391e124853bd7b16eafefd1dd4e', 'aligned-read preprocessing and reference-panel context'),
    ('P078', 9): ('c35b50c3e5219529b57d43fee58a4d44730477080943d72cb40c9a0c3cd8ff81', 'prior-work comparison, not an additional use'),
    ('P078', 30): ('0ec6b3831cb416078fa65539876680673549f4d3ac1d29c3e4e32ecbbfb5d13c', 'phased genotype and posterior-probability inputs to ancIBD'),
    ('P078', 37): ('3e783456cb6ca1d11d0c6f8dadd2ded5ce685490f846ea8ab7af508809984de4', 'separate downstream approximation from GT/GP to haploid dosages'),
    ('P078', 43): ('804627284dfd19f26348797558e7172e94cf02db7ad75c87ba9e6f6e6979e82a', 'separate downstream approximation of phased-genotype probabilities'),
    ('P078', 55): ('588c2ca39cf32e27b3eca5ba7d58cc568546b7af1dc875ff821bb5528d18662b', 'separate scikit-allel VCF-to-HDF5 transport'),
    ('P092', 51): ('1d14040434dc11ee0f9c3f474554e1f94676a4c1af69375d80c41dd359e36739', 'joint GLIMPSE2/Eagle genotype-imputation attribution')
}
EXCLUDED = {('P094', 16): 'fabf85642084033229c6279e7f13534fc950638aa7339f95754e244ce56ad0e0'}
REMAINING = {
    ('P078', 'ext-link', 'tail', 'd7f734c98cc0bbf8f8bd9943bedb66bcdebb96f0ae209660e209286ff20f2099'): 'Primary code-availability software list explicitly reports GLIMPSE 1.1.1; not an additional paper-tool use',
    ('P078', 'ext-link', 'text', '733bda522a42fe5b92ee8116dc8b2b776284c2d341287fa8357e29bf20219cbc'): 'Official GLIMPSE1 documentation link in the same primary code-availability context'
}
ATTRIBUTES = {('P078', 'ext-link', '{http://www.w3.org/1999/xlink}href', '733bda522a42fe5b92ee8116dc8b2b776284c2d341287fa8357e29bf20219cbc'): 'Official documentation URL metadata; no extra tool use'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    sources, contexts, excluded, remaining, attributes, reviews = {}, [], [], [], [], []
    seen, seen_excluded, seen_remaining, seen_attributes = set(), set(), set(), set()
    definitions = {x['id']: x for x in json.loads((root / DATA / 'tool-inventory.json').read_bytes())}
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
        for p in paragraphs:
            hits = PATTERN.findall(p['text'])
            if not hits:
                continue
            paragraph_mentions += len(hits)
            key, sha = (pid, p['paragraph_index']), digest(p['text'].encode())
            if key in EXCLUDED:
                require(sha == EXCLUDED[key], 'Ordinary-word exclusion differs')
                excluded.append(dict(paper_id=pid, paragraph_index=p['paragraph_index'], paragraph_sha256=sha,
                                     classification='Ordinary English glimpse; no GLIMPSE software attribution'))
                seen_excluded.add(key)
                continue
            require(key in PARAGRAPHS and PARAGRAPHS[key][0] == sha, 'Unreviewed GLIMPSE paragraph: ' + str(key))
            contexts.append(dict(paper_id=pid, paragraph_index=p['paragraph_index'], section=p['section'],
                                 paragraph_sha256=sha, classification=PARAGRAPHS[key][1]))
            seen.add(key)
        nonparagraph_mentions = 0

        def visit(node, inside=False):
            nonlocal nonparagraph_mentions
            own, sha = inside or node in covered, digest(ET.tostring(node))
            for part, skip in [('text', own), ('tail', inside)]:
                value = getattr(node, part) or ''
                if skip or not PATTERN.search(value):
                    continue
                key = (pid, node.tag, part, sha)
                require(key in REMAINING, 'Unreviewed remaining GLIMPSE text: ' + str(key))
                remaining.append(dict(paper_id=pid, tag=node.tag, part=part, xml_node_sha256=sha,
                                      classification=REMAINING[key]))
                seen_remaining.add(key)
                nonparagraph_mentions += len(PATTERN.findall(value))
                if key == ('P078', 'ext-link', 'tail', 'd7f734c98cc0bbf8f8bd9943bedb66bcdebb96f0ae209660e209286ff20f2099'):
                    require(re.search(r'GLIMPSE\s*\(v\.1\.1\.1\)', value) is not None,
                            'Primary code-availability edition cannot be inferred or substituted')
            for name, value in node.attrib.items():
                if not PATTERN.search(value):
                    continue
                key = (pid, node.tag, name, sha)
                require(key in ATTRIBUTES, 'Unreviewed GLIMPSE attribute: ' + str(key))
                attributes.append(dict(paper_id=pid, tag=node.tag, attribute=name, xml_node_sha256=sha,
                                       classification=ATTRIBUTES[key]))
                seen_attributes.add(key)
            for child in node:
                visit(child, own)

        visit(tree)
        require(len(PATTERN.findall(' '.join(tree.itertext()))) == paragraph_mentions + nonparagraph_mentions,
                'Unreviewed GLIMPSE mention spanning text fragments: ' + pid)
        if pid in ROLES:
            role = ROLES[pid]
            uses = [x for x in paper['tools'] if x['tool_id'] == 'glimpse']
            require(len(uses) == 1 and uses[0]['evidence_paragraph_index'] == role['index']
                    and uses[0]['evidence_paragraph_sha256'] == role['sha256']
                    and uses[0]['version_reported_near_name'] is None, 'Original use anchor/raw edition differs: ' + pid)
            support = [dict(paragraph_index=p['paragraph_index'], section=p['section'], paragraph_sha256=digest(p['text'].encode()))
                       for p in paragraphs if (pid, p['paragraph_index']) in PARAGRAPHS and p['paragraph_index'] != role['index']]
            review = dict(pmcid=paper['pmcid'], doi=paper['doi'], tool_id='glimpse',
                          evidence_paragraph_sha256=role['sha256'], use_summary=role['use_summary'],
                          implementation_scope_note=role['implementation_scope_note'], supporting_evidence=support)
            collector.validate_supporting_evidence(paragraphs, [review], {'glimpse': definitions['glimpse']})
            reviews.append(review)
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], bytes=len(raw), sha256=paper['xml_sha256'])
    require(len(sources) == 250 and seen == set(PARAGRAPHS) and seen_excluded == set(EXCLUDED)
            and seen_remaining == set(REMAINING) and seen_attributes == set(ATTRIBUTES) and len(reviews) == 3,
            'Whole GLIMPSE source population differs')
    return dict(schema_version=1, status='PASS_COMPLETE_FROZEN_XML_GLIMPSE_ROLE_CENSUS', primary_sources=sources,
                software_paragraphs=contexts, excluded_ordinary_word_contexts=excluded,
                remaining_text_contexts=remaining, attribute_contexts=attributes, proposed_reviews=reviews,
                paper_roles={pid: dict(raw_near_name_version=None, reported_generation=v['generation'],
                                      semantically_reported_edition=v['edition'],
                                      edition_source='primary-code-availability' if pid == 'P078' else 'patch-release-unreported')
                             for pid, v in ROLES.items()},
                counts=dict(papers=250, genuine_paper_tool_uses=3, software_paragraphs=9,
                            excluded_ordinary_word_paragraphs=1, remaining_text_contexts=2, attribute_contexts=1),
                supplementary_followup=dict(P071='Exact GLIMPSE2 patch version and author commands remain open',
                    P078='Supplementary Note3 corroborates1.1.1; exact historical author execution remains open',
                    P092='Supplementary imputation/QC recipe and division of work with Eagle remain open'),
                catalog_modified=False, catalog_credit=0, runtime_qualified=False,
                raw_primary_text_published=False, whole_goal_complete=False)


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
        require(json.loads(args.check.read_bytes()) == result, 'Complete GLIMPSE source-role report differs')
    print(json.dumps(dict(status=result['status'], counts=result['counts'], catalog_credit=0)))
