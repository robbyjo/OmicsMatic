"""Audit versioned MACS3 and HMMRATAC tool names in the digest-pinned 250-paper corpus."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
from collect_omics_review import paragraphs
MATCH=re.compile(r'(?<![A-Za-z0-9])(?:MACS[ -]?3(?:\.\d+)*|HMM[-_ ]?RATAC)(?![A-Za-z])',re.I)
def sha(b):return hashlib.sha256(b).hexdigest()
def identify(root):
    sources=json.loads((ROOT/'docs/literature/omics-2023-2026/papers.json').read_bytes());hashes={};found={}
    for paper in sources:
        pid=paper['paper_id'];raw=gzip.decompress((root/(paper['pmcid']+'.xml.gz')).read_bytes());hashes[pid]=sha(raw);assert hashes[pid]==paper['xml_sha256']
        tree=ET.fromstring(raw);ps=[]
        if not MATCH.search(' '.join(''.join(tree.itertext()).split())):continue
        for p in paragraphs(tree):
            if MATCH.search(p['text']):
                matches=[m.group() for m in MATCH.finditer(p['text'])];first=MATCH.search(p['text'])
                ps.append(dict(section=p['section'],paragraph_index=p['paragraph_index'],matched_text=first.group(),matches=matches,
                               sha256=sha(p['text'].encode()),context=p['text'][max(0,first.start()-100):first.end()+250]))
        refs=[e.get('id') for e in tree.findall('.//ref-list/ref') if MATCH.search(''.join(e.itertext()))]
        found[pid]=dict(pmcid=paper['pmcid'],doi=paper['doi'],xml_sha256=hashes[pid],paragraphs=ps,refs=refs)
    return hashes,found
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--xml-cache',type=Path,required=True);parser.add_argument('--out',type=Path,required=True);a=parser.parse_args()
    h,f=identify(a.xml_cache)
    assert len(h)==250
    assert set(f)=={'P003','P007','P023','P110','P133','P171'}
    roles={'P003':'CUT&RUN P-value tracks and peaks','P007':'paired-end q-value peak calling without MACS model fitting',
           'P023':'duplicate filtering and HMMRATAC narrow peak calling on baseline RPE1 and Jurkat ATAC-seq',
           'P110':'broad peak calling with species-specific genome sizes',
           'P133':'q-value-based peak calling after Picard duplicate marking','P171':'paired-end CENH3 ChIP-seq peak calling relative to input'}
    for pid,p in f.items():
        p['stated_role']=roles[pid];p['names_hmmratac']=any(any('hmm' in w.lower() for w in v['matches']) for v in p['paragraphs'])
        for v in p['paragraphs']:del v['context']
    assert {k for k,v in f.items() if v['names_hmmratac']}=={'P023'}
    primary=f['P023']['paragraphs'][0].copy();primary['matched_text']='hmmratac'
    assert primary['paragraph_index']==64 and primary['sha256']=='5f0d5f51a732f50c13a5cc691a1ef600519252540110e9d0a67c219ddfa356b7'
    f['P023']['primary']=primary
    f['P023']['source_pipeline']=dict(Trim_Galore='0.5.0',Bowtie2='2.3.4.1',genome='hg19',MACS3='3.0.3',
        ATAC_SRA={'RPE1':['SRR30621812'],'Jurkat':['SRR12368304','SRR12368305']},downloaded_ENCODE_peaks=['ENCFF439EIO','ENCFF246KRE'])
    obj=dict(status='PASS',frozen_papers=len(h),named_MACS3_papers=len(f),named_HMMRATAC_papers=1,direct_uses=1,
             papers=f,xml_corpus_sha256=sha(json.dumps(h,sort_keys=True,separators=(',',':')).encode()))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8',newline='\n')
