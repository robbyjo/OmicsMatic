"""Profile measured, coordinate-preserving local windows on public Illumina BAM/CRAM with EHDN 0.9.0."""
import argparse, concurrent.futures, gzip, hashlib, json, re, subprocess
from pathlib import Path
from urllib.request import urlopen
D=Path.home()/'.local/opt/omicsmatic/expansionhunter-denovo/0.9.0'
FGA,FGB=102151574,102171726
ZA,ZB=72777694,72797757
SOURCE='https://www.ebi.ac.uk/ena/cram/md5/a5437debe2ef9c9ef8f3ea2874ae1d82'
ZURL='https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr16;start=72777694;end=72797757'
def run(args,**kw):return subprocess.run([str(x)for x in args],check=True,**kw)
def fasta(path,label,seq):
    path.write_bytes(('>'+label+'\n').encode()+b''.join(seq[i:i+70]+b'\n'for i in range(0,len(seq),70)));run(['samtools','faidx',path])
def localize(data,chrom,offset,stop,label):
    lines=[];dropped=0;mismatch=0
    for line in data.decode().splitlines():
        if line.startswith('@'):
            if line.startswith('@SQ') or line.startswith('@PG'):continue
            if line.startswith('@HD'):lines.append(line);lines.append(f'@SQ\tSN:{label}\tLN:{stop-offset}')
            else:lines.append(line)
            continue
        s=line.split('\t');start=int(s[3])-1
        assert s[2]==chrom
        end=start+sum(int(k)for k,op in re.findall(r'(\d+)([MIDNSHP=X])',s[5]) if op in 'MDN=X')
        if start<offset or end>stop or s[6]not in ('=','*',chrom) or (s[6]!='*'and not offset<int(s[7])<=stop):
            dropped+=1;continue
        s[2]=label;s[3]=str(start-offset+1)
        if s[6]in ('=',chrom):s[6]='=';s[7]=str(int(s[7])-offset)
        lines.append('\t'.join(s[:11]+[f for f in s[11:]if not f.startswith(('SA:Z:','XA:Z:'))]))
    return ('\n'.join(lines)+'\n').encode(),dropped
def main(root):
    root=root.resolve();ref=root/'refs';panel=root/'panel';out=root/'profiles';out.mkdir(exist_ok=True)
    fa=ref/'GRCh38-chr13.fa'
    if not fa.exists():
        seq=urlopen(SOURCE,timeout=150).read().upper();assert len(seq)==114364328 and hashlib.md5(seq).hexdigest()=='a5437debe2ef9c9ef8f3ea2874ae1d82';fasta(fa,'chr13',seq)
    seq=b''.join(fa.read_bytes().splitlines()[1:]);assert hashlib.md5(seq).hexdigest()=='a5437debe2ef9c9ef8f3ea2874ae1d82'
    z=json.load(urlopen(ZURL))['dna'].upper().encode();assert hashlib.sha256(z).hexdigest()=='e6d747c06ffe0d6fc6b580a5f021d94e8facac2afd63c0b802dbf37f05d7002f'
    loci={'ZFHX3':('chr16',ZA,ZB,z),'FGF14':('chr13',FGA,FGB,seq[FGA:FGB])}
    for name,(chrom,a,b,dna)in loci.items():
        assert len(dna)==b-a;fasta(ref/(name+'.fa'),name,dna)
    cohort=json.loads((panel/'selection.json').read_text());hets=json.loads((ref/'FGF14-haplotypes.json').read_bytes())
    selections={n:max(hets[n+'.pat']['longest_pure_units'],hets[n+'.mat']['longest_pure_units']) for n in cohort if n+'.pat'in hets and n+'.mat'in hets}
    tasks=[(n,'ZFHX3') for n in cohort]+[(n,'FGF14')for n in selections]
    (root/'FGF14-pure-max.json').write_text(json.dumps(selections))
    def work(tx):
        n,name=tx;d=out/name/n;d.mkdir(exist_ok=True,parents=True);chrom,a,b,_=loci[name];fasta_file=ref/(name+'.fa')
        if not (d/'window.bam').exists():
            if name=='ZFHX3':data=subprocess.check_output(['samtools','view','--no-PG','-h',panel/n/'region.bam'])
            else:
                url=json.loads((panel/n/'region.json').read_bytes())['source'];idx=d/'source.crai'
                if not idx.exists():idx.write_bytes(urlopen(url+'.crai',timeout=180).read())
                full=d/'source-region.sam.gz'
                if not full.exists():
                    data=subprocess.check_output(['samtools','view','-h','--no-PG','-T',fa,'-X',url,idx,f'{chrom}:{a+1}-{b}']);full.write_bytes(gzip.compress(data,compresslevel=4,mtime=0))
                else:data=gzip.decompress(full.read_bytes())
            reduced,removed=localize(data,chrom,a,b,name)
            run(['samtools','view','--no-PG','-b','-o',d/'window.bam','-'],input=reduced);run(['samtools','index',d/'window.bam'])
            (d/'prepare.json').write_text(json.dumps(dict(excluded_boundary_or_other_contig=removed,source_window=f'{chrom}:{a+1}-{b}',origin_start0=a,source_profile_assembly='GRCh38')))
        for mode,flags in [('default',[]),('mapq60',['--max-irr-mapq','60'])]:
            if not (d/(mode+'.str_profile.json')).exists():
                with (d/(mode+'.log')).open('wb') as log:run([D/'bin/ExpansionHunterDenovo','profile','--reads',d/'window.bam','--reference',fasta_file,'--output-prefix',d/mode,*flags],stdout=log,stderr=log)
        return tx
    with concurrent.futures.ThreadPoolExecutor(max_workers=5)as pool:list(pool.map(work,tasks))
    print('completed',len(tasks),'profiles x two settings')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
