"""Verify the application of the cancerit NanoSeq caller against all 250 fixed articles."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs

ROOT = Path(__file__).resolve().parents[3]
OUTPUT = ROOT / 'docs/literature/nanoseq/PAPERS-SOURCE-ROLES.json'
NAME = re.compile(r'\bnano[ -]?seq|\bnanorate sequencing', re.I)
ROLES = {
    'P036': {5: 'comparison with the NanoSeq validation subset',
             51: 'NanoSeq library method', 53: 'alternative non-duplex control library',
             62: 'software use, cancerit/NanoSeq 3.5.5, within-participant controls'},
    'P111': {6: 'reported NanoSeq burden and signature results', 15: 'comparison with whole-genome results',
             24: 'discussion', 40: 'software use, PASS SNVs and indels, matched normal, contamination QC',
             42: 'downstream signature extraction', 68: 'data access', 75: 'duplicate data access section'},
}


def audit(cache):
    papers = json.loads((ROOT / 'docs/literature/omics-2023-2026/papers.json').read_bytes())
    applied = {}
    references = {}
    for paper in papers:
        pid = paper['paper_id']
        raw = gzip.decompress((cache / (paper['pmcid'] + '.xml.gz')).read_bytes())
        assert sha256(raw).hexdigest() == paper['xml_sha256']
        article = ET.fromstring(raw)
        matches = [p for p in paragraphs(article) if NAME.search(p['text'])]
        refs = [ref.get('id') for ref in article.findall('.//ref-list/ref')
                if NAME.search(''.join(ref.itertext()))]
        if refs:
            references[pid] = refs
        if not matches:
            continue
        assert [p['paragraph_index'] for p in matches] == list(ROLES[pid])
        applied[pid] = dict(doi=paper['doi'], pmcid=paper['pmcid'], xml_sha256=paper['xml_sha256'],
                            paragraphs=[dict(index=p['paragraph_index'], section=p['section'],
                                             sha256=sha256(p['text'].encode()).hexdigest(),
                                             role=ROLES[pid][p['paragraph_index']]) for p in matches])
    assert len(papers) == 250 and set(applied) == set(ROLES) and not references
    return dict(articles_checked=len(papers), applied=applied, reference_name_matches=references,
                primary_method_citation=dict(P036='CR16', P111='CR17'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache', type=Path, required=True)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = (json.dumps(audit(args.xml_cache), indent=2, ensure_ascii=False) + '\n').encode()
    if args.write and not OUTPUT.exists():
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_bytes(report)
    assert OUTPUT.read_bytes() == report
    print('Verified 250 source digests and two applied software roles.')
