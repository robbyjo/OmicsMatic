"""Locate HDP mutational-signature analysis and distinguish other Dirichlet processes."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
from collect_omics_review import paragraphs

NAME=re.compile(r'\bHDP\b|nicolaroberts/hdp|hierarchical[\s–—-]+dirichlet',re.I)
MATCHES={'P036':[9,67,68],'P146':[9,45,49,63]}
USES={'P036':'Bayesian extraction and exposure estimation for SBS, ID and DBS signatures in normal tissues.',
      'P146':'A second hierarchical Dirichlet process extracted mutation signatures across phylogenetic branches.'}
DOC=ROOT/'docs/literature/hdp/PAPERS-SOURCE-ROLES.json'


def audit(cache):
    papers=json.loads((ROOT/'docs/literature/omics-2023-2026/papers.json').read_bytes())
    applied={}; references={}
    for paper in papers:
        pid=paper['paper_id'];data=gzip.decompress((cache/(paper['pmcid']+'.xml.gz')).read_bytes())
        assert sha256(data).hexdigest()==paper['xml_sha256']
        doc=ET.fromstring(data)
        body=[p for p in paragraphs(doc) if NAME.search(p['text'])]
        if body:
            assert [p['paragraph_index'] for p in body]==MATCHES[pid]
            applied[pid]=dict(doi=paper['doi'],pmcid=paper['pmcid'],xml_sha256=paper['xml_sha256'],role=USES[pid],
                              software_version='0.1.5' if pid=='P146' else 'not stated in article',
                              paragraphs=[dict(index=p['paragraph_index'],section=p['section'],sha256=sha256(p['text'].encode()).hexdigest(),
                                    interpretation=('separate N-dimensional VAF clustering algorithm' if pid=='P146' and p['paragraph_index']==45 else 'signature analysis')) for p in body])
        hits=[r.get('id') for r in doc.findall('.//ref-list/ref') if NAME.search(''.join(r.itertext()))]
        if hits:references[pid]=hits
    assert len(papers)==250 and set(applied)==set(MATCHES) and references=={'P146':['CR65']}
    return dict(articles_checked=len(papers),applied=applied,reference_name_matches=references)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--xml-cache',required=True,type=Path);p.add_argument('--write',action='store_true')
    a=p.parse_args();data=(json.dumps(audit(a.xml_cache),indent=2)+'\n').encode()
    if a.write:
        DOC.parent.mkdir(parents=True,exist_ok=True);DOC.write_bytes(data)
    assert DOC.read_bytes()==data
    print('Verified 250 stored papers and two signature analyses.')
