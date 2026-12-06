"""Compare WashU 54.0.4 and its actual Straw bundle with native regional contact extraction."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile
import urllib.request

SOURCE = '97a18543afb410c8b03785a37bd22c88082a45e9'
ROOT = f'https://raw.githubusercontent.com/lidaof/eg-react/{SOURCE}/frontend/src/'
SOURCES = {
    'HicSource.js': (ROOT+'dataSources/HicSource.js','20617082307dd9bf38a78e16b84c582fb35ea789e26994e39f8d551233c8b46a'),
    'LongRangeTrackConfig.ts': (ROOT+'components/trackConfig/LongRangeTrackConfig.ts','eb863380c1dc25145230d6ee7eb0b5d1085d18ba6f5240931b9957d28aa020a4'),
    'binning.js': (ROOT+'model/binning.js','fce8800e958db2e002af57b02bffd700991790056cb93ace3ac6741ecb353f16'),
    'BinIndexer.js': (ROOT+'model/BinIndexer.js','b5d21b56e7fd43b8710aa7ee259b471d79b2355415e3ce4309a534a01482953e'),
    'util.ts': (ROOT+'util.ts','2206bfd7efccea50247f0abebfae6dc12bab0425e353ec7a1f78d82a8946bdf8'),
    'hic-straw.tgz': ('https://registry.npmjs.org/hic-straw/-/hic-straw-2.0.3.tgz','c6f59228a2748aa184b98cc210d73ba18496d950fa0734bf97bfeb1ffad62340'),
    'test.hic': ('https://raw.githubusercontent.com/aidenlab/straw/82fba9cf7f323a432bad4ac9a33d1ee65de00a47/R/inst/extdata/test.hic','0ca7413ec9a0e245ba265cff36c5ba951d47d3d60be169e51534c0292d79c5f2'),
    'test_chr22.hic': ('https://raw.githubusercontent.com/igvteam/hic-straw/6cf5848480906f7a6ec32200b550236b5268cd1e/test/data/test_chr22.hic','32d3f8448f858d0b4bac2bdb56f190d43eb8447aaf47a8d4bacb1029d5c8f499'),
    'GM12878-loops.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/GSE63525_GM12878_primary+replicate_HiCCUPS_looplist.txt.gz','83e2f0c74dd713b1bbf889d982c6905c138f248147656bf29542db3bad46df97'),
}


def digest(path):
    with path.open('rb') as data:
        return hashlib.file_digest(data, 'sha256').hexdigest()


def prepare(root):
    root.mkdir(exist_ok=True, parents=True)
    for filename, (url, want) in SOURCES.items():
        f = root/filename
        if not f.exists():
            with urllib.request.urlopen(url) as response:
                data = response.read()
            assert hashlib.sha256(data).hexdigest() == want, filename
            f.write_bytes(data)
        assert digest(f) == want, filename
    js = root/'package/dist/hic-straw.min.js'
    js.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(root/'hic-straw.tgz') as package:
        js.write_bytes(package.extractfile('package/dist/hic-straw.min.js').read())
    assert digest(js) == '8a9257c00a6a629325aa05614df39777d6d05172b6de674698d6ef268cc03983'
    loops = 0
    with gzip.open(root/'GM12878-loops.txt.gz','rt') as raw, (root/'linked.bed').open('w') as bed:
        for row in csv.DictReader(raw, delimiter='\t'):
            a = ['chr'+row['chr1'],row['x1'],row['x2']]
            b = ['chr'+row['chr2'],row['y1'],row['y2']]
            for left, right in [(a,b),(b,a)]:
                bed.write('\t'.join(left + [f'{right[0]}:{right[1]}-{right[2]},{row["o"]}']) + '\n')
            loops += 1
    return loops


def region(chrom, start, end):
    return dict(chr=chrom, start=start, end=end)


def pos(r):
    return f'{r["chr"]}:{r["start"]+1}-{r["end"]}'


def compare(source, native):
    with source.open() as a, native.open() as b:
        left=list(csv.reader(a,delimiter='\t'));right=list(csv.reader(b,delimiter='\t'))
    assert left[0]==right[0] and len(left)==len(right)
    numeric=[]
    for r,s in zip(left[1:],right[1:]):
        assert r[:6]==s[:6], (r,s)
        x,y=float(r[6]),float(s[6])
        assert x.hex()==y.hex(),(r,s)
        numeric.append(x)
    return dict(rows=len(numeric),ordered_loci_equal=True,all_scores_binary64_equal=True,
                minimum_score=min(numeric,default=None),maximum_score=max(numeric,default=None))


def main():
    ap=argparse.ArgumentParser()
    for name in ['work','jar','node','receipt']:
        ap.add_argument('--'+name,type=Path,required=True)
    op=ap.parse_args()
    root=op.work.resolve(); j=op.jar.resolve(); node=op.node.resolve()
    loops=prepare(root)
    cases={}
    axial=region('chr22',22000000,23000000)
    x,y=region('chr1',0,100000000),region('chr2',20000000,95000000)
    def case(name, file, size, norm, regions, kind='hic'):
        cases[name]=dict(file=file,size=size,norm=norm,regions=regions,kind=kind)
    for norm in ['NONE','KR','VC','VC_SQRT']:
        case('chr22_'+norm,'test_chr22.hic',10000,norm,[axial])
    case('auto_strict_50','test_chr22.hic','auto','NONE',[region('22',22000000,22500000)])
    case('nearest_tie','test_chr22.hic',7500,'KR',[region('chr22',22000001,22999999)])
    case('long_window','test_chr22.hic',25000,'VC',[region('chr22',17000001,47000001)])
    case('reversed_cis','test_chr22.hic',10000,'KR',[region('chr22',22700000,23000000),region('chr22',22000000,22600000)])
    case('forward_trans','test.hic','auto','SCALE',[x,y])
    case('reversed_trans','test.hic','auto','SCALE',[y,x])
    case('absent_normalization','test_chr22.hic',10000,'SCALE',[axial])
    case('absent_per_axis_vector','test_chr22.hic',2500000,'KR',[x,region('chr22',15000000,51000000)])
    case('missing_chromosome','test.hic',2500000,'NONE',[region('nonexistent',0,10000000)])
    case('hiccups_chr9','linked.bed',None,None,[region('chr9',36000000,39000000)],'longrange')
    case('hiccups_chr1','linked.bed',None,None,[region('chr1',0,249250621)],'longrange')
    run_dir=root/('verify-'+digest(j)[:12])
    run_dir.mkdir()
    results={}
    oracle=Path(__file__).with_name('native_contact_oracle.cjs').resolve()
    for name,cfg in cases.items():
        dest=run_dir/name;dest.mkdir()
        conf=dest/'original-conf.json';conf.write_text(json.dumps(cfg))
        orig=dest/'original.tsv';native=dest/'native'
        command=[str(node),str(oracle),str(root),str(conf),str(orig)]
        proc=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (dest/'original.log').write_text(proc.stdout); assert proc.returncode==0,(name,proc.stdout[-2000:])
        cmd=['java','-jar',str(j),'washu','contacts' if cfg['kind']=='hic' else 'longrange','--region',pos(cfg['regions'][0]),'--genome','hg19']
        if cfg['kind']=='hic':cmd+=['--hic',str(root/cfg['file']),'--bin-size',str(cfg['size']),'--normalization',cfg['norm']]
        else:cmd+=['--bed',str(root/cfg['file'])]
        if len(cfg['regions'])==2:cmd+=['--region2',pos(cfg['regions'][1])]
        proc=subprocess.run(cmd+['--out',str(native)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (dest/'native.log').write_text(proc.stdout); assert proc.returncode==0,(name,proc.stdout[-2000:])
        results[name]={'configuration':cfg,'original_exit':0,'packaged_exit':0,**compare(orig,native/'contacts.tsv'),
                       'warning':(native/'WARNINGS.md').read_text().strip() if (native/'WARNINGS.md').exists() else None}
    assert all(results[k]['rows']>0 for k in results if k not in ['missing_chromosome','absent_normalization'])
    assert results['missing_chromosome']['rows']==results['absent_normalization']['rows']==0
    assert 'raw counts' in results['absent_per_axis_vector']['warning']
    wrong=run_dir/'wrong-build'
    proc=subprocess.run(['java','-jar',str(j),'washu','contacts','--region',pos(axial),'--hic',str(root/'test_chr22.hic'),'--genome','hg38','--out',str(wrong)],capture_output=True)
    assert proc.returncode==2 and not (wrong/'contacts.tsv').exists()
    receipt=dict(status='PASS',jar_sha256=digest(j),source_commit=SOURCE,hic_straw='2.0.3',records_across_queries=sum(v['rows'] for v in results.values()),
                 linked_source_rows=loops,sources={k:dict(url=v[0],sha256=v[1]) for k,v in SOURCES.items()},cases=results,assembly_mismatch_exit=2,
                 scope='Independent original HicSource and longrange text-track methods plus the exact distributed Straw bundle. Each query starts with a fresh source and cache. Genomic loops were encoded bidirectionally with the deposited observed field; they are a separate control from P089.')
    op.receipt.write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__':
    main()
