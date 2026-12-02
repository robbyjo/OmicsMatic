# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Replay every case-insensitive Azimuth context in the complete frozen 250 XMLs.

No package version is inferred from an adjacent tool; no new review/family credit.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tools/literature'))
import collect_omics_review as collector
from catalog_fixed_cohort import verify_fixed_cohort

DATA = 'docs/literature/omics-2023-2026'
PRIOR = 'docs/literature/slingshot-reviewed-source-audit/ROLES.json'
PATTERN = re.compile(r'(?<![A-Za-z0-9_])azimuth(?![A-Za-z0-9_])', re.I)
EXPECTED = {'contexts': [{'paper_id': 'P018',
               'paragraph_index': 108,
               'sha256': '8aa9388aa892ee1dab37a73eb90fe3a303495f7c1ec83b2c1771b1f121727149'},
              {'paper_id': 'P083',
               'paragraph_index': 2,
               'sha256': 'f4a30c24f19471bafe6b5ddc9ef5d410d995e2bdbe86f05e21788e7a5c3091a1'},
              {'paper_id': 'P123',
               'paragraph_index': 16,
               'sha256': '7597f0febf0b856d6c85d13811f9b77fa0bd8f0240c2aed6a079d9728b33a696'},
              {'paper_id': 'P123',
               'paragraph_index': 47,
               'sha256': 'b55f72d8feffa1697c9019be3a6805b0c07526c83b97c3dcd771129946572480'},
              {'paper_id': 'P187',
               'paragraph_index': 11,
               'sha256': '58ac9792cf8896bfda3de1bf31e236c08c0b85816eaabaf7b072d5c650072460'},
              {'paper_id': 'P213',
               'paragraph_index': 8,
               'sha256': '99ec8907e64001860c1085122ac81cc827a0c958e5ed0e38b16117f1fda38d9c'},
              {'paper_id': 'P213',
               'paragraph_index': 33,
               'sha256': '4a66f18131bcd37f445923bb487bb5beb3e20225f4c0552c27d994bf1be27ae9'},
              {'paper_id': 'P213',
               'paragraph_index': 41,
               'sha256': '9526bc2a3219cf5b080e28aabb23898b67a72aba82e64a257fd424de46babd77'}],
 'outside': [{'paper_id': 'P018',
              'xml_path': 'article/body[1]/sec[5]/fig[3]/caption[1]/p[1]/bold[1]',
              'part': 'tail',
              'sha256': 'd75467cc4e073c9c4fc6b14e2469a903359e22cde52aaedfedf6fc542290427c'},
             {'paper_id': 'P018',
              'xml_path': 'article/body[1]/sec[5]/fig[3]/caption[1]/p[1]/bold[2]',
              'part': 'tail',
              'sha256': '8475a527e611126877b066b0bf59af886a007475ee0edf6f810af308603ca113'}],
 'attributes': [{'paper_id': 'P187',
                 'xml_path': 'article/body[2]/sec[1]/sec[6]/p[3]/ext-link[1]',
                 'attribute': '{http://www.w3.org/1999/xlink}href',
                 'sha256': '420c0e6bd6dff38f98081d58291bf0e4ee19adc1a096f60fc09434f37beb311a'}]}
PRIOR_PIN = {'bytes': 11298, 'sha256': 'fcfae57e483e3d604bebb056a1fb2584f47f670dbfb09795b2b2e347f382cafd'}


def require(value, message):
    if not value:
        raise ValueError(message)


def pin(raw):
    return dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())


def collect(root, cache):
    papers = json.loads((root / DATA / 'papers.json').read_bytes())
    verify_fixed_cohort(root, root / DATA, papers)
    raw_roles = (root / PRIOR).read_bytes()
    require(pin(raw_roles) == PRIOR_PIN, 'Retained original reviewed role source differs')
    roles = [r for r in json.loads(raw_roles)['roles'] if r['tool_id'] == 'azimuth']
    require([r['paper_id'] for r in roles] == ['P123', 'P187', 'P213'], 'Three original reviewed roles required')
    contexts, outside, attributes, sources = [], [], [], {}
    for paper in papers:
        pid = paper['paper_id']
        raw = gzip.decompress((cache / (paper['pmcid'] + '.xml.gz')).read_bytes())
        require(pin(raw)['sha256'] == paper['xml_sha256'], 'Frozen XML changed: ' + pid)
        sources[pid] = dict(pmcid=paper['pmcid'], doi=paper['doi'], **pin(raw))
        tree = ET.fromstring(raw)
        paragraphs = list(collector.paragraphs(tree))
        hits = [p for p in paragraphs if PATTERN.search(p['match_text'])]
        covered = {n for n in tree.iter('p') if collector.words(n) in {p['text'] for p in hits}}
        for p in hits:
            contexts.append(dict(paper_id=pid, paragraph_index=p['paragraph_index'],
                                 sha256=pin(p['text'].encode())['sha256']))

        def visit(node, path, inside=False):
            own = inside or node in covered
            for part, skip in [('text', own), ('tail', inside)]:
                value = getattr(node, part) or ''
                if not skip and PATTERN.search(value):
                    outside.append(dict(paper_id=pid, xml_path=path, part=part, sha256=pin(value.encode())['sha256']))
            for name, value in node.attrib.items():
                if PATTERN.search(value):
                    attributes.append(dict(paper_id=pid, xml_path=path, attribute=name, sha256=pin(value.encode())['sha256']))
            for i, child in enumerate(node):
                visit(child, path + '/' + child.tag + '[' + str(i) + ']', own)
        visit(tree, tree.tag)
        uses = [u for u in paper['tools'] if u['tool_id'] == 'azimuth']
        role = next((r for r in roles if r['paper_id'] == pid), None)
        require(len(uses) == (1 if role else 0), 'Named software membership changed: ' + pid)
        if role:
            use = uses[0]
            require(use['version_reported_near_name'] is None and role['original_reported_version'] is None,
                    'Unreported Azimuth edition must stay unreported: ' + pid)
            expected_anchors = [(a['paragraph_index'], a['paragraph_sha256']) for a in role['primary_anchors']]
            actual_anchors = [(p['paragraph_index'], pin(p['text'].encode())['sha256']) for p in hits]
            require(actual_anchors == expected_anchors, 'Complete positive primary anchors differ: ' + pid)
            require((use['evidence_paragraph_index'], use['evidence_paragraph_sha256']) in actual_anchors,
                    'Raw selected primary anchor differs: ' + pid)
            require(use['use_summary'] == role['use_summary'] and use['implementation_scope_note'] == role['implementation_scope_note'],
                    'Existing individually reviewed use must remain unchanged: ' + pid)
    require(dict(contexts=contexts, outside=outside, attributes=attributes) == EXPECTED,
            'New/changed named paragraph, outside text or attribute requires semantic review')
    return dict(schema_version=1, status='PASS_COMPLETE_FROZEN_AZIMUTH_SOURCE_ROLE_CENSUS',
        primary_sources=sources, named_paragraphs=contexts, remaining_text_contexts=outside, attribute_contexts=attributes,
        already_reviewed_paper_roles=roles,
        dispositions=dict(P018='Paragraph108 and two figure-caption text nodes describe angular visual-field coordinates, not software. Earlier retraction remains in place.',
                          P083='Background description of a competing reference-mapping platform; no executed Azimuth use is established.',
                          P123='PBMC reference-informed manual annotation; marker genes and previous studies remain separate evidence.',
                          P187='Liver-reference annotation transfer; the matching URL attribute adds no independent use.',
                          P213='PBMC L1/L2 classification plus L2 marker-panel use. Seurat4.4.0 is not an Azimuth version; author label merging and exclusions are separate.'),
        counts=dict(papers=250, paragraph_contexts=8, positive_software_use_papers=3, positive_method_result_paragraphs=6,
                    background_paragraphs=1, angular_paragraphs=1, remaining_text_contexts=2, attribute_contexts=1),
        source_reviewers={n:pin((root/n).read_bytes()) for n in ['tools/literature/azimuth051/source_audit.py',
            'tools/literature/collect_omics_review.py', 'tools/literature/catalog_fixed_cohort.py', PRIOR]},
        original_ledger_entries_preserved=True, raw_primary_text_published=False, runtime_qualified=False,
        historical_reference_releases_inferred=False, author_recipe_reproduced=False, catalog_modified=False,
        new_primary_review_credit=0, new_family_credit=0, whole_goal_complete=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--xml-cache', type=Path, required=True)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--out', type=Path)
    choice.add_argument('--check', type=Path)
    args = parser.parse_args()
    try:
        result = collect(args.root.resolve(), args.xml_cache.resolve())
        if args.out:
            with args.out.open('x', encoding='utf8', newline='\n') as stream:
                stream.write(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
        else:
            require(json.loads(args.check.read_bytes()) == result, 'Saved complete source census differs')
        print(json.dumps(dict(status=result['status'], counts=result['counts'], new_family_credit=0)))
    except Exception as error:
        raise SystemExit('FAIL2: no complete source review admitted. Preserve frozen XML/metadata, inspect the changed context and use a new report: ' + str(error))
