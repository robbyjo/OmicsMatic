"""Build a chr21 panel at the four EA deletion sites from indexed public sequence.
Run in a fresh private work directory containing refs/ with the SEQC2 VCF and the IGSR index.
Only public cell-line and public 1000 Genomes targeted alignment records are queried.
"""
import concurrent.futures, csv, gzip, hashlib, io, json, os, subprocess, sys
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path.cwd()
PANEL = ROOT / "panel"
PANEL.mkdir(mode=0o700, exist_ok=True)
NCBI = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG"
REF_URL = NCBI + "/technical/reference_genome/GRCh38/GRCh38.d1.vd1.fa"
IGSR = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/"
REGION = "chr21"
def run(cmd, **kwargs):
    return subprocess.run(list(map(str,cmd)),check=True,**kwargs)
def fetch(url):
    return urlopen(url, timeout=100).read()
def main():
    src = next((ROOT/"refs").glob("tumor.illumina.delly.EA_T_1.vcf.gz"))
    result = []
    with gzip.open(src,"rt") as f, (PANEL/"sites.vcf").open("w") as out:
        for line in f:
            if line.startswith('##'):
                out.write(line)
            elif line.startswith('#'):
                out.write('\t'.join(line.rstrip().split('\t')[:8])+'\n')
            else:
                cols=line.rstrip().split('\t')
                if cols[0] != REGION or 'SVTYPE=DEL' not in cols[7].split(';'): continue
                end = int(dict(k.split('=',1) for k in cols[7].split(';') if '=' in k)['END'])
                result.append((cols[2],int(cols[1]),end))
                out.write('\t'.join(cols[:8])+'\n')
    assert len(result) == len(set(result)) == 4
    run(['bcftools','view','-Ob','-o',PANEL/'sites.bcf',PANEL/'sites.vcf'])
    run(['bcftools','index','-f',PANEL/'sites.bcf'])
    fai = fetch(REF_URL+'.fai').decode()
    _,length,offset,w,b=next(r.split('\t') for r in fai.splitlines() if r.startswith(REGION+'\t'))
    n,o,w,b=map(int,(length,offset,w,b))
    last=o+(n-1)//w*b+(n-1)%w
    with urlopen(Request(REF_URL,headers={'Range':f'bytes={o}-{last}'}),timeout=120) as r:
        assert r.status==206
        seq=b''.join(r.read().split()).upper()
    assert len(seq)==n
    md5=hashlib.md5(seq).hexdigest()
    fasta=PANEL/'chr21.fa'
    with fasta.open('wb') as f:
        f.write(b'>chr21\n')
        for i in range(0,n,70): f.write(seq[i:i+70]+b'\n')
    run(['samtools','faidx',fasta])
    windows=[(pos-10001,end+10000) for _,pos,end in result]+[(30000000,30250000)]
    bed=PANEL/'windows.bed'
    bed.write_text(''.join(f'{REGION}\t{s}\t{e}\n' for s,e in sorted(windows)))
    rows=csv.DictReader((s for s in (ROOT/'refs/igsr-sequence.index').open() if not s.startswith('##')),delimiter='\t')
    ceu=sorted({(r['SAMPLE_NAME'],r['RUN_ID']) for r in rows if r['POPULATION']=='CEU'})
    assert len({s for s,a in ceu})==len(ceu)
    samples=[]
    for name,acc in ceu[:20]:
        url=f'{IGSR}{acc}/{name}.final.cram'; samples.append((name,url,url+'.crai'))
    for status in ['T','N']:
        name=f'WGS_EA_{status}_1.bwa.dedup'
        base=f'{NCBI}/data/WGS/{name}'; samples.append((name,base+'.bam',base+'.bai'))
    def convert(item):
        name,url,index=item
        folder=PANEL/name;folder.mkdir(exist_ok=True)
        idx=folder/('source.'+('crai' if url.endswith('cram') else 'bai'))
        if not idx.exists(): idx.write_bytes(fetch(index))
        sam=folder/'slice.sam'; bam=folder/'slice.bam'
        if not bam.exists():
            cmd=['samtools','view','-h','-T',str(fasta),'-M','-L',str(bed),'-X',url,str(idx)]
            with sam.open('wb') as fo, (folder/'fetch.log').open('wb') as log:
                run(cmd,cwd=folder,stdout=fo,stderr=log)
            seen=0;transmates=0;m5=None;rgs=set()
            with sam.open() as f,(folder/'single-contig.sam').open('w') as out:
                for line in f:
                    c=line.rstrip('\n').split('\t')
                    if c[0]=='@SQ':
                        d=dict(x.split(':',1) for x in c[1:])
                        if d['SN']!=REGION:continue
                        m5=d.get('M5'); assert int(d['LN'])==n and (not m5 or m5==md5)
                    elif c[0]=='@RG':
                        d=dict(x.split(':',1) for x in c[1:]);rgs.add(d.get('SM'))
                    elif not c[0].startswith('@'):
                        assert c[2]==REGION
                        if c[6] not in ('=',REGION,'*'):
                            transmates+=1
                            continue
                        seen+=1
                    out.write(line)
            assert seen>0 and len(rgs)==1
            (folder/'slice.meta.json').write_text(json.dumps(dict(reads=seen,omitted_other_contig_mates=transmates,reference_m5=m5,sample=list(rgs)[0],source=url)))
            tmp=folder/'temp.bam';run(['samtools','view','-b','-o',tmp,folder/'single-contig.sam']);tmp.rename(bam)
            run(['samtools','index',bam])
        return str(bam)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool: files=list(pool.map(convert,samples))
    executable=Path.home()/'.local/opt/omicsmatic/delly/0.7.6/bin/delly'
    with (PANEL/'genotype.log').open('w') as log:
        run([executable,'call','-t','DEL','-g',fasta,'-v',PANEL/'sites.bcf','-o',PANEL/'genotypes.bcf',*files],stdout=log,stderr=log)
    with (PANEL/'genotypes.vcf').open('w') as out:run(['bcftools','view',PANEL/'genotypes.bcf'],stdout=out)
    (PANEL/'scope.json').write_text(json.dumps(dict(sites=result,reference_md5=md5,source=REF_URL,ceu=20,matched_pair=2,windows=windows),indent=2))
if __name__=='__main__':main()
