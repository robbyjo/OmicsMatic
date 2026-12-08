"""Recover released supplements/scripts and verify the SEQC2 deposit against NCBI digests."""
import argparse, concurrent.futures, hashlib, json, re, urllib.request
from pathlib import Path
P042_COMMIT="ff4d27a3d5f78dae7ffa6587943a315dce12d6fe"
P082_COMMIT="34dba322b1be72b40ca4c0e76fe31fada5668f66"
BASE="https://pmc-oa-opendata.s3.amazonaws.com/"
CALL="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SVs/VCFs/"
def get(url):return urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Open-omics-study-provenance'}),timeout=90).read()
def main(root):
    refs=root/'refs';refs.mkdir(parents=True,exist_ok=True)
    fb=BASE+'PMC12851938.1/';other=BASE+'PMC11631769.1/';seq=BASE+'PMC9746098.1/'
    names={'p042-code.zip':'https://codeload.github.com/RyulKim-Inocras/breast_cancer/zip/'+P042_COMMIT,'p042-supplement.docx':fb+'41586_2025_9812_MOESM1_ESM.docx','p042-tables.xlsx':fb+'41586_2025_9812_MOESM3_ESM.xlsx','p042-review.pdf':fb+'41586_2025_9812_MOESM4_ESM.pdf','PMC12851938.1.xml':fb+'PMC12851938.1.xml','PMC9746098.1.xml':seq+'PMC9746098.1.xml','13059_2022_2816_MOESM4_ESM.xlsx':seq+'13059_2022_2816_MOESM4_ESM.xlsx','P082-supplement.pdf':other+'41588_2024_1999_MOESM1_ESM.pdf','igsr-sequence.index':'https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index'}
    git='https://api.github.com/repos/amleppa/scNOVA-CITE_paper/git/trees/'+P082_COMMIT+'?recursive=1'
    tree=json.loads(get(git))
    files=[r['path'] for r in tree['tree'] if r['type']=='blob' and (r['path']=='README.md' or r['path'].endswith('.Rmd'))]
    assert len(files)==9
    for path in files:names['P082-scripts/'+path]='https://raw.githubusercontent.com/amleppa/scNOVA-CITE_paper/'+P082_COMMIT+'/'+path
    html=get(CALL).decode();calls=sorted(set(re.findall(r'href="(tumor\.illumina\.delly\.[A-Z]+_T_[123]\.vcf\.gz)"',html)))
    assert len(calls)==11
    for name in calls:names[name]=CALL+name
    def pull(item):
        name,url=item;p=refs/name;p.parent.mkdir(parents=True,exist_ok=True)
        if not p.exists():
            data=get(url);temp=p.with_suffix(p.suffix+'.new');temp.write_bytes(data);temp.replace(p)
        data=p.read_bytes()
        row=dict(name=name,source=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
        if name in calls:
            official=get(url+'.md5').decode();md5=hashlib.md5(data).hexdigest()
            assert re.search(r'\b'+md5+r'\b',official,re.I)
            row['ncbi_md5_verified']=md5
        return row
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:records=list(pool.map(pull,sorted(names.items())))
    pattern=re.compile(rb'\bdelly(?:2)?\b',re.I)
    counts={p:len(pattern.findall((refs/'P082-scripts'/p).read_bytes()))for p in files}
    assert sum(counts.values())==0
    text=refs/'P082-supplement.pdf.txt'
    if text.exists():assert not pattern.search(text.read_bytes())
    (root/'STUDY-INTAKE.json').write_text(json.dumps(dict(status='PASS',sources=records,ncbi_callsets_verified=len(calls),P082_repository_commit=P082_COMMIT,P082_repository_delly_matches=counts,P082_supplement_delly_matches=0 if text.exists() else None,P042_repository_commit=P042_COMMIT,raw_clinical_access='EGA controlled-access study EGAS50000001377, WGS EGAD50000001994. Inocras public landing page presented a login. The clinical callset, raw reads and matched normal panel were not obtained.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
