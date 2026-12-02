"""Verify DEPICT uses in eligible paper paragraphs against the frozen XML cohort."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/literature'))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

DATA=ROOT/'docs/literature/omics-2023-2026'
TOKEN=re.compile(r'(?<!\w)depict(?!\w)',re.I)
LONG_NAME=re.compile(r'data[- ‐‑]driven expression[- ‐‑]prioriti[sz]ed integration for complex traits',re.I)
ANCHORS={
    'P035':{35:'cc6526cc447d53a9aad54f7e6bd35e00b34ccbcc547c5eb02350d7aabd46b36d'},
    'P074':{9:'06d46814e0e314f21da6551d3012fe5518458821084650797d58bcde9a7fd0b9',
            51:'2481f6fc065be25432cc690ad04053518716611fe0812b0a2bb10f63f67c94db',
            68:'002257e696ef36f9d35543759534a5477765d35d67c2b0d8ce1f35a3b2b0a4a7',
            76:'002257e696ef36f9d35543759534a5477765d35d67c2b0d8ce1f35a3b2b0a4a7'},
    'P162':{15:'04f53cff87aa578198a59a31d245a19b123cde52b43ff6f560314bb2d019412a',
            40:'c942128675f11fb3a9ffc8d6152e0f1f88729516eb5d68ecb7864dbfa646e14b'},
}
ROLES={
    'P035':dict(role='annotation reuse',edition=None,analysis='Tissue-specific gene-expression annotations derived from GTEx and DEPICT entered the stratified Genomic SEM analysis. The paper reports using the resulting annotations.',direct_DEPICT_execution_reported=False),
    'P074':dict(role='gene-set enrichment',edition='v1',release=None,analysis='DEPICT tested gene sets in the multi-ancestry aortic stenosis GWAS. The reported significance rule is P < 0.05 / 10968. The authors then used Jaccard similarities and R apcluster 1.4.11 to group sets. Enrichr supplied a separate annotation.',direct_DEPICT_execution_reported=True),
    'P162':dict(role='tissue and cell-type enrichment',edition='v1 rel194',analysis='DEPICT assigned genes and tested tissue and cell-type enrichment in the Hashimoto thyroiditis GWAS. MAGMA supplied the companion analysis.',direct_DEPICT_execution_reported=True),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def collect(cache):
    papers=json.loads((DATA/'papers.json').read_bytes())
    verify_fixed_cohort(ROOT,DATA,papers)
    contexts={}
    spellings=Counter()
    lowercase=[]
    sources={}
    for p in papers:
        pid=p['paper_id']
        raw=gzip.decompress((cache/(p['pmcid']+'.xml.gz')).read_bytes())
        if digest(raw)!=p['xml_sha256']:
            raise ValueError('Changed primary text for '+pid)
        sources[pid]=p['xml_sha256']
        for para in paragraphs(ET.fromstring(raw)):
            text=para['match_text']
            tokens=TOKEN.findall(text)
            spellings.update(tokens)
            index=para['paragraph_index']
            sig=digest(para['text'].encode())
            if 'DEPICT' in tokens or LONG_NAME.search(text):
                contexts.setdefault(pid,{})[index]=sig
            if 'depict' in tokens:
                # The two URL occurrences are the author's software links. All
                # other lowercase occurrences in this frozen set are prose verbs.
                count=tokens.count('depict')
                linked=text.count('github.com/perslab/depict')
                lowercase.append(dict(paper=pid,index=index,sha256=sig,ordinary_verb=count-linked,software_link=linked))
    if contexts!=ANCHORS or spellings!=Counter(DEPICT=10,depict=29) or sum(r['software_link'] for r in lowercase)!=2:
        raise ValueError('Changed acronym, full name or lowercase candidate population. Review the new source context.')
    records={}
    for p in papers:
        pid=p['paper_id']
        uses=[u for u in p['tools'] if u['tool_id']=='depict']
        if len(uses)!=int(pid in ROLES):
            raise ValueError('Changed DEPICT membership in '+pid)
        if uses:
            u=uses[0]
            if contexts[pid][u['evidence_paragraph_index']]!=u['evidence_paragraph_sha256']:
                raise ValueError('Different selected source: '+pid)
            records[pid]=dict(ROLES[pid],doi=p['doi'],pmcid=p['pmcid'],xml_sha256=sources[pid],
                    original_near_name_version=u['version_reported_near_name'],paragraphs=contexts[pid])
    return dict(papers_checked=len(papers),source_population_sha256=digest(json.dumps(sources,sort_keys=True).encode()),
                scope='Eligible full-text paragraphs; citation numbers removed for matching, complete paragraph digests retained.',
                positive_paragraphs=sum(map(len,contexts.values())),uppercase_mentions=spellings['DEPICT'],lowercase_contexts=lowercase,
                papers=records,reviewed_direct_software_roles=2,reviewed_annotation_reuse_roles=1,
                canonical_reviews_added=0,validated_family_credit=0)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache',required=True,type=Path)
    parser.add_argument('--check',type=Path)
    args=parser.parse_args()
    data=collect(args.xml_cache)
    encoded=json.dumps(data,indent=2,ensure_ascii=False)+'\n'
    if args.check:
        if json.loads(encoded)!=json.loads(args.check.read_bytes()):
            parser.exit(1,'Saved source roles differ.\n')
        print('Verified 250 primary texts, three paper roles, and seven positive paragraphs.')
    else:
        print(encoded,end='')
