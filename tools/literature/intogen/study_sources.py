"""Locate direct IntOGen uses and their cited compendium in the frozen 250 articles."""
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
from collect_omics_review import paragraphs

NAME = re.compile(r'\bint[ -]?o[ -]?gen\b', re.I)
COMPENDIUM = '10.1038/s41568-020-0290-x'
RECEIPT = ROOT / 'docs/literature/intogen/PAPERS-SOURCE-ROLES.json'
SCOPE = {
    'P042': ([6, 43, 47], [6, 43, 44, 45, 46, 47], 'CR17', '2023 (primary driver pipeline)',
             'Seven-method somatic driver discovery in 1,364 breast cancers and external recurrence across the 14 cohorts in Supplementary Table 11.'),
    'P169': ([49], [21, 49], 'CR46', '1 February 2020 (driver database)',
             'Annotation of the 208 prioritized colorectal cancer genes using published colorectal driver cohorts.'),
}


def audit(cache):
    papers = json.loads((ROOT / 'docs/literature/omics-2023-2026/papers.json').read_bytes())
    applied, reference_matches, named_references = {}, {}, {}
    for paper in papers:
        xml = gzip.decompress((cache / (paper['pmcid']+'.xml.gz')).read_bytes())
        assert hashlib.sha256(xml).hexdigest() == paper['xml_sha256']
        doc = ET.fromstring(xml)
        pid = paper['paper_id']
        refs = doc.findall('.//ref-list/ref')
        mentions = [r.get('id') for r in refs if NAME.search(''.join(r.itertext()))]
        if mentions:
            named_references[pid] = mentions
        cited = [r.get('id') for r in refs if COMPENDIUM in ET.tostring(r, encoding='unicode') or
                 'compendium of mutational cancer driver genes' in ''.join(r.itertext()).lower()]
        if cited:
            reference_matches[pid] = cited
        body = list(paragraphs(doc))
        matches = [p['paragraph_index'] for p in body if NAME.search(p['text'])]
        if matches:
            expected, evidence, ref, version, role = SCOPE[pid]
            assert matches == expected and ref in cited
            applied[pid] = dict(doi=paper['doi'], pmcid=paper['pmcid'], xml_sha256=paper['xml_sha256'],
                                named_paragraphs=matches, version=version, role=role, cited_reference=ref,
                                evidence=[dict(paragraph_index=p['paragraph_index'], section=p['section'],
                                               sha256=hashlib.sha256(p['text'].encode()).hexdigest())
                                          for p in body if p['paragraph_index'] in evidence])
    assert len(papers) == 250 and set(applied) == set(SCOPE)
    assert reference_matches == {'P036': ['CR14'], 'P042': ['CR17'], 'P084': ['CR1'], 'P169': ['CR46']}
    return dict(articles_checked=len(papers), applied=applied, compendium_reference_matches=reference_matches,
                name_matches_in_reference_text=named_references,
                additional_citations={
                    'P036': 'The paper cites the compendium when describing the choice of 30 driver-gene regions for a duplex panel based on their mutation frequencies. A software run or specific database query is not reported.',
                    'P084': 'A background reference about subdividing common cancers by somatic driver mutations.'})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache', required=True, type=Path)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = (json.dumps(audit(args.xml_cache), indent=2)+'\n').encode()
    if args.write:
        RECEIPT.write_bytes(data)
    assert RECEIPT.read_bytes() == data
    print('Verified the fixed 250 articles, direct applications and compendium citations.')
