"""Find CRUK CI Ampliconseq applications in the 250 canonical article texts."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'tools/literature'))
from collect_omics_review import paragraphs

NAME = re.compile(r'\bampliconseq\b', re.I)
DEST = ROOT / 'docs/literature/ampliconseq/PAPERS-SOURCE-ROLES.json'
ROLES = {
    'P056': 'VarDict in Ampliconseq on paired GRCm39-aligned reads, with post-calling mutation and coverage filters.',
    'P165': 'Orthogonal confirmation of replicate-based mutation calls using per-amplicon positional noise, followed by a separate outlier filter.',
}


def audit(cache):
    papers = json.loads((ROOT / 'docs/literature/omics-2023-2026/papers.json').read_bytes())
    applied = {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper['pmcid'] + '.xml.gz')).read_bytes())
        assert sha256(raw).hexdigest() == paper['xml_sha256']
        doc = ElementTree.fromstring(raw)
        hits = [p for p in paragraphs(doc) if NAME.search(p['text'])]
        if hits:
            pid = paper['paper_id']
            applied[pid] = dict(
                pmcid=paper['pmcid'], doi=paper['doi'], xml_sha256=paper['xml_sha256'],
                role=ROLES[pid], historical_pipeline_version=None, historical_vardict_edition=None,
                reported_minimum_allele_fraction=0.01 if pid=='P056' else 0.0001,
                paragraphs=[dict(index=p['paragraph_index'], section=p['section'],
                                 sha256=sha256(p['text'].encode()).hexdigest()) for p in hits])
    assert len(papers)==250 and set(applied)==set(ROLES)
    return dict(articles_checked=len(papers), applied=applied, upstream_reference_tag='1.0',
                upstream_reference_commit='48e81e68c12eac2e161b5fda80a6fbfed77eb709')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache',required=True,type=Path)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    encoded=(json.dumps(audit(args.xml_cache),indent=2)+'\n').encode()
    if args.write:
        DEST.parent.mkdir(exist_ok=True,parents=True)
        DEST.write_bytes(encoded)
    assert DEST.read_bytes()==encoded
    print('250 source hashes verified.')
