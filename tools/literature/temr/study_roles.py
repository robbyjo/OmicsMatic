"""Review source context for every TEMR mention in the pinned 250-paper corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
from collect_omics_review import paragraphs
PATTERN=re.compile(r'\bTEMR\b|trans[-\s]ethnic\s+Mendelian\s+randomization',re.I)
def sha(s):return hashlib.sha256(s).hexdigest()


def screen(cache):
    papers=json.loads((ROOT/'docs/literature/omics-2023-2026/papers.json').read_bytes())
    checked=[];hits={}
    for paper in papers:
        p=paper['paper_id'];raw=gzip.decompress((cache/(paper['pmcid']+'.xml.gz')).read_bytes())
        if sha(raw)!=paper['xml_sha256']:raise ValueError('XML digest mismatch: '+p)
        checked.append([p,sha(raw)]);root=ET.fromstring(raw)
        if not PATTERN.search(' '.join(root.itertext())):continue
        para=[{'index':r['paragraph_index'],'section':r['section'],'sha256':sha(r['text'].encode())}
              for r in paragraphs(root) if PATTERN.search(r['match_text'])]
        hits[p]={'matched_paragraphs':para}
        if p=='P177':
            tool,=[t for t in paper['tools'] if t['tool_id']=='temr']
            primary,=[x for x in para if x['sha256']==tool['evidence_paragraph_sha256']]
            result={'primary':primary,'doi':paper['doi'],'pmcid':paper['pmcid'],'reported_release':None,
              'roles':['New trans-ethnic Mendelian randomization estimator evaluated by simulations.',
                       'Applied to GWAS summary associations of biomarkers with five diseases across three target ancestries and a European auxiliary cohort.'],
              'clinical_sources':'Publisher workbook S8-S14','source_package':'https://github.com/hhoulei/TEMR',
              'simulation_code':'https://github.com/hhoulei/TEMR_Simul'}
    if len(checked)!=250 or set(hits)!={'P177'}:raise ValueError('Review additional candidates: '+str(set(hits)))
    return {'screened':250,'source_xml_corpus_sha256':sha(json.dumps(checked,separators=(',',':')).encode()),
            'pattern':PATTERN.pattern,'includes_references':True,'candidates':hits,'direct':['P177'],'papers':{'P177':result}}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cache',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();a.output.parent.mkdir(exist_ok=True,parents=True)
    with a.output.open('x',encoding='utf-8') as f:json.dump(screen(a.cache),f,indent=2);f.write('\n')
