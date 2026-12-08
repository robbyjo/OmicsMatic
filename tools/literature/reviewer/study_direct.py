"""Apply REViewer 0.2.7 to both observed ZFHX3 graph designs in the independently sequenced public panel."""
import argparse,concurrent.futures,csv,json,os,subprocess,tarfile
from pathlib import Path
from study_restore import OLD,ARCH,INV,sha
def cmd(argv,log):
    with log.open('w')as f:subprocess.run(list(map(str,argv)),stdout=f,stderr=subprocess.STDOUT,check=True)
def main(root):
    os.umask(0o077);root=root.resolve();refs=root/'refs';panel=root/'panel'
    sample=json.loads((panel/'selection.json').read_bytes())
    old=OLD/'p179-expansionhunter-study.tar.gz';inv=json.loads((OLD/'inventory.json').read_bytes())
    assert sha(old)==ARCH and sha(OLD/'inventory.json')==INV
    need={f'panel/{s}/region.bam' for s in sample}|{f'panel/{s}/region.bam.bai' for s in sample}
    with tarfile.open(old,'r|gz')as f:
        seen=set()
        for e in f:
            if e.name not in need:continue
            p=root/e.name;p.write_bytes(f.extractfile(e).read());assert sha(p)==inv[e.name][1];seen.add(e.name)
    assert seen==need
    genome=refs/'GRCh38-chr16.fa';simple=refs/'P179-ZFHX3-hg38.json'
    seq=''.join(subprocess.check_output(['samtools','faidx',genome,'chr16:72787695-72787757'],text=True).splitlines()[1:])
    codons=[seq[i:i+3]for i in range(0,len(seq),3)]
    assert len(codons)==21 and codons.count('ACT')==1 and set(codons)=={'GCC','ACC','ACT'}
    left=72787694;right=left+len(seq);brk=left+codons.index('ACT')*3
    name='ZFHX3';split=refs/'ZFHX3-fixed-interruption.json'
    split.write_text(json.dumps([dict(LocusId=name,LocusStructure='(RCC)*ACT(RCC)*',ReferenceRegion=[f'16:{left}-{brk}',f'16:{brk+3}-{right}'],VariantId=['ZFHX3_left','ZFHX3_right'],VariantType=['Repeat','Repeat'])],indent=2)+'\n')
    runtime=Path.home()/'.local/opt/omicsmatic';eh=runtime/'expansionhunter/5.0.0/bin/ExpansionHunter';rev=runtime/'reviewer/0.2.7/bin/REViewer'
    def process(pair):
        design,s=pair
        out=root/design/s;out.mkdir(parents=True,exist_ok=True);src=panel/s;catalog=simple
        if design=='split':
            cmd([eh,'--reads',src/'region.bam','--reference',genome,'--variant-catalog',split,'--output-prefix',out/'source'],out/'eh.log')
            src=out;prefix='source';catalog=split
        else:prefix='original'
        cmd(['samtools','sort','-o',out/'sorted.bam',src/(prefix+'_realigned.bam')],out/'sort.log')
        cmd(['samtools','index',out/'sorted.bam'],out/'index.log')
        cmd([rev,'--reads',out/'sorted.bam','--vcf',src/(prefix+'.vcf'),'--reference',genome,'--catalog',catalog,'--locus',name,'--output-prefix',out/'pileup'],out/'command.log')
        assert all((out/('pileup.'+suffix)).stat().st_size for suffix in ['ZFHX3.svg','metrics.tsv','phasing.tsv'])
    with concurrent.futures.ThreadPoolExecutor(max_workers=6)as e:list(e.map(process,[(k,s) for k in ['direct','split']for s in sample]))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
