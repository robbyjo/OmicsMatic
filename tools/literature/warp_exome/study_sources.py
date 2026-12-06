"""Audit citations and applications of the Broad single-sample exome workflow."""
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

NAME = re.compile(r'\bWARP\b|Exome[\s_-]*Germline[\s_-]*Single[\s_-]*Sample|WDL Analysis Research Pipelines', re.I)
OUTPUT = ROOT / 'docs/literature/warp-exome/PAPERS-SOURCE-ROLES.json'
ROLES = {'P168': (40, '3.0.0', 'Single-sample exome preprocessing and gVCF/CRAM generation. ChrY and MT excluded; chrX diploid in both sexes. Joint genotyping and pQTL analysis are downstream.'),
         'P230': (6, '3.0.4', 'Single-sample processing of hg38-aligned short reads in the trio exome analysis. Six heterozygous de novo HDAC3 substitutions were reported. Figure S1 shows two families.')}


def audit(cache):
    papers = json.loads((ROOT / 'docs/literature/omics-2023-2026/papers.json').read_bytes())
    applied, citations = {}, {}
    for paper in papers:
        pid = paper['paper_id']
        xml = gzip.decompress((cache / (paper['pmcid'] + '.xml.gz')).read_bytes())
        assert hashlib.sha256(xml).hexdigest() == paper['xml_sha256']
        article = ET.fromstring(xml)
        refs = [r.get('id') for r in article.findall('.//ref-list/ref') if NAME.search(''.join(r.itertext()))]
        if refs:
            citations[pid] = refs
        hits = [p for p in paragraphs(article) if NAME.search(p['text'])]
        if hits:
            index, version, role = ROLES[pid]
            assert [p['paragraph_index'] for p in hits] == [index] and version in hits[0]['text']
            applied[pid] = dict(doi=paper['doi'], pmcid=paper['pmcid'], xml_sha256=paper['xml_sha256'],
                                paragraph_index=index, section=hits[0]['section'], version=version, role=role,
                                paragraph_sha256=hashlib.sha256(hits[0]['text'].encode()).hexdigest())
    assert len(papers) == 250 and set(applied) == set(ROLES) and citations == {'P168': ['CR76']}
    return dict(articles_checked=len(papers), applied=applied, reference_name_matches=citations)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache', type=Path, required=True)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    receipt = (json.dumps(audit(args.xml_cache), indent=2) + '\n').encode()
    if args.write:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        with OUTPUT.open('xb') as fh:
            fh.write(receipt)
    assert OUTPUT.read_bytes() == receipt
    print('Verified 250 sources and two applied WARP releases.')
