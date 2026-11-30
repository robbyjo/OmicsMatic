"""Reconcile every WhatsHap mention in the complete frozen primary XML corpus.

This creates role-review drafts, not catalog or implementation credit. It does
not publish article text or infer an unreported author version or command line.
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
# Numeric versions and inline citation numbers can touch the software name.
PATTERN = re.compile(r'(?<![A-Za-z])whats[\s\-\u2010-\u2015]*hap(?![A-Za-z])', re.I)
ROLES = {
    'P210': dict(index=21, sha256='626b2ffcb54ef497c581ccf036385e59a0df0f130eecb755eaf12da2951b540b',
        raw_reported_version=None, method_reported_version=None,
        use_summary='Used WhatsHap for read-backed phasing across all autosomes in BioBank Japan, where trios were unavailable. This supported evaluation of statistical phase and recessive coding-burden analyses. Trio-based switch-error estimates for Genes & Health and UK Biobank are separate validation contexts and are not attributed to WhatsHap.',
        implementation_scope_note='An exact author WhatsHap edition is not reported in the selected primary Methods. The supported original 2.3/2.4 runtimes are explicit user selections, not an inferred BBJ author environment. Supplementary Note S3 remains open for command-level recipe review; no trio inference, burden analysis or whole-paper reproduction is claimed.'),
    'P214': dict(index=9, sha256='e9fd004791b874738b6d491b0fc29645d548d0cc65a2f4f19d0723ff2d4fc42c',
        raw_reported_version='2.4', method_reported_version='2.4',
        use_summary='Used WhatsHap2.4 for SNV phasing and haplotype tagging in a PacBio HiFi long-read genome-sequencing workflow, with reads aligned to GRCh38 by pbmm2. Variant calling and structural-variant/repeat/copy-number analyses used distinct named tools. A primary comparison-table row also associates WhatsHap2.4 with the haplotig-generation workflow; that row is supporting evidence, not an additional paper-tool use.',
        implementation_scope_note='The source identifies edition2.4, but the narrative list does not establish every computational dependency or command order. Table S5 and the deposited HiFi code remain open for exact author settings. Native VCF/BAM integrity components and original fixture executions do not establish complete PacBio pipeline or biological reproduction.'),
    'P247': dict(index=83, sha256='15ea26b5f4a59b5783f1376a210febc87fa21e895357c9eb28f96b57a2cdbece',
        raw_reported_version=None, method_reported_version='2.3',
        use_summary='Phased pre-existing DeepVariant1.1 HiFi HPRC SNP/indel calls with WhatsHap phase2.3, then haplotagged the reads before Sniffles2.4 structural-variant calling. RTG vcfmerge3.12.1 merged variant callsets for the Locityper benchmark. WhatsHap supplies read-based phase and read tags in that chain; it is not the Locityper genotyper or the structural-variant caller.',
        implementation_scope_note='The primary paragraph explicitly names phase edition2.3 although the original near-name version-extraction field is null. Preserve that raw field and use a separate semantic version annotation. Full benchmark region selection, reference/callset provenance, Sniffles/RTG composition, biological accuracy and whole-paper reproduction remain separate.')
}
# Exact XML node identities; bibliography/table entries do not add paper-tool uses.
ADDITIONAL = {
    ('P210', 'named-content', 'text', '65d422a25d75b09d1a851b307e068498cfff8295d6482bf30485493d0c18bd72'):
        'Bibliography for the WhatsHap methods paper; supports the existing P210 use only',
    ('P214', 'td', 'text', '0205707334314675f8ff7d0b5d09fef227ee248c00d694578705b02a35ee3128'):
        'Primary comparison table lists WhatsHap2.4 in the haplotig-generation row; supports the existing P214 use only',
    ('P247', 'named-content', 'text', '00a513be2a47207775dfdb1cfee1785c2b500664e57413434760df457c87413e'):
        'Bibliography for the WhatsHap methods paper; supports the existing P247 use only'
}
ATTRIBUTES = {
    ('P210', 'ext-link', '{http://www.w3.org/1999/xlink}href', '484af91f9fd1d47580e6868a732c644aaf813883a5223674debb8cbc8557d1e2'):
        'Bibliography search-link metadata for the same WhatsHap reference; no additional tool use'
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(value):
    return hashlib.sha256(value).hexdigest()


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    sources, contexts, additional, attributes, reviews = {}, [], [], [], []
    seen_additional, seen_attributes = set(), set()
    definitions = {x['id']: x for x in json.loads((root / DATA / 'tool-inventory.json').read_bytes())}
    for paper in papers:
        pid = paper['paper_id']
        with gzip.open(cache / (paper['pmcid'] + '.xml.gz'), 'rb') as stream:
            raw = stream.read(16000001)
        require(len(raw) <= 16000000 and digest(raw) == paper['xml_sha256'], 'Complete frozen primary XML differs: ' + pid)
        tree = ET.fromstring(raw)
        require(any((x.text or '').strip().lower() == paper['doi'].lower()
                    for x in tree.findall('front/article-meta/article-id')), 'Primary DOI differs: ' + pid)
        paragraphs = list(collector.paragraphs(tree))
        paragraph_texts = {x['text'] for x in paragraphs}
        covered = {n for n in tree.iter('p') if collector.words(n) in paragraph_texts}
        paragraph_mentions = 0
        for p in paragraphs:
            hits = PATTERN.findall(p['text'])
            if not hits:
                continue
            paragraph_mentions += len(hits)
            require(pid in ROLES, 'Unreviewed WhatsHap paper context: ' + pid)
            role = ROLES[pid]
            require(p['paragraph_index'] == role['index'] and digest(p['text'].encode()) == role['sha256'],
                    'Unreviewed WhatsHap paragraph: ' + pid)
            observations = [x for x in paper['tools'] if x['tool_id'] == 'whatshap']
            require(len(observations) == 1, 'Whole named paper-tool population differs: ' + pid)
            use = observations[0]
            require(use['evidence_paragraph_index'] == role['index']
                    and use['evidence_paragraph_sha256'] == role['sha256']
                    and use['version_reported_near_name'] == role['raw_reported_version'],
                    'Original source anchor or raw version extraction changed: ' + pid)
            contexts.append(dict(paper_id=pid, paragraph_index=p['paragraph_index'], section=p['section'],
                paragraph_sha256=role['sha256'], raw_near_name_version=role['raw_reported_version'],
                semantically_reported_edition=role['method_reported_version'],
                use_summary=role['use_summary'], implementation_scope_note=role['implementation_scope_note'],
                whole_author_recipe_qualified=False, whole_paper_reproduced=False))
            review = dict(pmcid=paper['pmcid'], doi=paper['doi'], tool_id='whatshap',
                evidence_paragraph_sha256=role['sha256'], use_summary=role['use_summary'],
                implementation_scope_note=role['implementation_scope_note'], supporting_evidence=[])
            collector.validate_supporting_evidence(paragraphs, [review], {'whatshap': definitions['whatshap']})
            reviews.append(review)
        nonparagraph_mentions = 0

        def visit(node, inside=False):
            nonlocal nonparagraph_mentions
            own = inside or node in covered
            node_hash = digest(ET.tostring(node))
            for part, skip in [('text', own), ('tail', inside)]:
                text = getattr(node, part) or ''
                hits = PATTERN.findall(text)
                if skip or not hits:
                    continue
                key = (pid, node.tag, part, node_hash)
                require(key in ADDITIONAL, 'Unreviewed remaining WhatsHap XML text context: ' + str(key))
                seen_additional.add(key); nonparagraph_mentions += len(hits)
                additional.append(dict(paper_id=pid, tag=node.tag, part=part,
                    xml_node_sha256=node_hash, classification=ADDITIONAL[key]))
            for name, value in node.attrib.items():
                if not PATTERN.search(value):
                    continue
                key = (pid, node.tag, name, node_hash)
                require(key in ATTRIBUTES, 'Unreviewed WhatsHap XML attribute context: ' + str(key))
                seen_attributes.add(key)
                attributes.append(dict(paper_id=pid, tag=node.tag, attribute=name,
                    xml_node_sha256=node_hash, classification=ATTRIBUTES[key]))
            for child in node:
                visit(child, own)

        visit(tree)
        # Separate text blocks: concatenating adjacent table cells would turn
        # "0.15.3" + "WhatsHap" into a false single word and hide its boundary.
        require(len(PATTERN.findall(' '.join(tree.itertext()))) == paragraph_mentions + nonparagraph_mentions,
                'Unreviewed WhatsHap mention spanning XML text fragments: ' + pid)
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], bytes=len(raw), sha256=paper['xml_sha256'])
    require(len(sources) == 250 and {x['paper_id'] for x in contexts} == set(ROLES)
            and len(contexts) == 3 and seen_additional == set(ADDITIONAL)
            and seen_attributes == set(ATTRIBUTES), 'Whole WhatsHap source-context census differs')
    return dict(schema_version=1, status='PASS_COMPLETE_FROZEN_XML_WHATSHAP_ROLE_CENSUS',
        primary_sources=sources, software_paragraphs=contexts, remaining_text_contexts=additional,
        attribute_contexts=attributes, proposed_reviews=reviews,
        counts=dict(papers=250, genuine_paper_tool_uses=3, software_paragraphs=3,
                    supporting_table_cells=1, bibliography_text_contexts=2, bibliography_attribute_contexts=1),
        author_recipe_open_items=['P210 Supplementary Note S3 and unreported author edition',
                                'P214 Table S5 and deposited HiFi code',
                                'P247 complete benchmark composition and input/reference provenance'],
        catalog_modified=False, catalog_credit=0, raw_primary_text_published=False, whole_goal_complete=False)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=ROOT)
    p.add_argument('--xml-cache', type=Path, required=True)
    p.add_argument('--out', type=Path)
    p.add_argument('--check', type=Path)
    a = p.parse_args()
    require((a.out is None) != (a.check is None), 'Select exactly one NEW output or an existing source report to check')
    value = collect(a.root.resolve(), a.xml_cache.resolve())
    if a.out is not None:
        with a.out.open('xb') as stream:
            stream.write((json.dumps(value, indent=2, ensure_ascii=False) + '\n').encode())
    else:
        require(json.loads(a.check.read_bytes()) == value, 'Whole source-role report differs')
    print(json.dumps(dict(status=value['status'], counts=value['counts'], catalog_credit=0)))
