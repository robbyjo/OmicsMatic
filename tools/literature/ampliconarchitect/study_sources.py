"""Audit the frozen paper set for AmpliconArchitect and its separately named extraction suite."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/'tools/literature'))
from collect_omics_review import paragraphs

AA = re.compile(r'\bamplicon[\s–—-]*architect\b', re.I)
OTHER = re.compile(r'\bamplicon[\s–—-]*(?:classifier|suite)\b', re.I)
DEST = ROOT/'docs/literature/ampliconarchitect/PAPERS-SOURCE-ROLES.json'
ROLES = {
    'P011': ('Analysis of published human tumour breakpoint reconstructions, with separate classifier labels.',
             [19,20,63], [64,65], None),
    'P042': ('Direct ecDNA amplicon detection and characterization in breast tumour genomes.',
             [42], [19,20,22], '1.2'),
}


def audit(cache):
    papers = json.loads((ROOT/'docs/literature/omics-2023-2026/papers.json').read_bytes())
    hits, references, auxiliary = {}, {}, {}
    for paper in papers:
        pid = paper['paper_id']
        data = gzip.decompress((cache/(paper['pmcid']+'.xml.gz')).read_bytes())
        assert sha256(data).hexdigest() == paper['xml_sha256']
        xml = ElementTree.fromstring(data)
        ps = paragraphs(xml)
        named = [p['paragraph_index'] for p in ps if AA.search(p['text'])]
        related = [p['paragraph_index'] for p in ps if OTHER.search(p['text'])]
        if related:
            auxiliary[pid] = related
        if named:
            role, expected, complements, version = ROLES[pid]
            assert named == expected
            hits[pid] = dict(doi=paper['doi'], pmcid=paper['pmcid'], xml_sha256=paper['xml_sha256'],
                             role=role, reported_version=version, explicitly_named_paragraphs=named,
                             paragraphs=[dict(index=p['paragraph_index'], section=p['section'],
                                              sha256=sha256(p['text'].encode()).hexdigest())
                                         for p in ps if p['paragraph_index'] in expected+complements])
        matched = [r.get('id') for r in xml.findall('.//ref-list/ref') if AA.search(' '.join(r.itertext()))]
        if matched:
            references[pid] = matched
    assert len(papers)==250 and set(hits)==set(ROLES)
    return dict(articles_checked=len(papers), applied=hits, named_references=references,
                classifier_or_suite_body_mentions=auxiliary)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache', required=True, type=Path)
    parser.add_argument('--write', action='store_true')
    args=parser.parse_args()
    result=(json.dumps(audit(args.xml_cache), indent=2)+'\n').encode()
    if args.write:
        DEST.parent.mkdir(parents=True, exist_ok=True)
        DEST.write_bytes(result)
    assert DEST.read_bytes()==result
    print('Verified all 250 archived articles and both applied studies.')
