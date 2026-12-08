"""Qualify both study graphs on historical REViewer and the packaged entry points."""
import argparse,concurrent.futures,hashlib,os,subprocess
from pathlib import Path
JAR="53083de4e9958af0e85a48b7388bc77ede3e851e76a28ce30e5741497fb7aa0c"
def main(root,jar):
    root=root.resolve();jar=jar.resolve();os.umask(0o077)
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==JAR
    refs=root/'refs';binary=Path.home()/'.local/opt/omicsmatic/reviewer/0.2.7/bin/REViewer'
    def run(pair):
        design,d=pair;s=d.name;out=root/'package'/design/s;out.mkdir(parents=True,exist_ok=True)
        cat=refs/('P179-ZFHX3-hg38.json' if design=='direct' else 'ZFHX3-fixed-interruption.json')
        vcf=root/'panel'/s/'original.vcf' if design=='direct' else d/'source.vcf'
        jobs=[('original',['--vcf',vcf,'--catalog',cat,'--locus','ZFHX3','--executable',binary,'--reads',d/'sorted.bam','--reference',refs/'GRCh38-chr16.fa']),('pileup-summary',['--svg',d/'pileup.ZFHX3.svg']),('graph-evidence',['--reads',d/'sorted.bam','--locus','ZFHX3'])]
        for op,a in jobs:
            if (out/op).is_dir():continue
            with (out/(op+'.log')).open('w')as f:
                p=subprocess.run(list(map(str,['java','-Xmx384m','-jar',jar,'reviewer',op,*a,'--out',out/op])),cwd=out,stdout=f,stderr=subprocess.STDOUT)
            if p.returncode:raise RuntimeError(f"{op} {design}: exit {p.returncode}")
    pairs=[(k,d)for k in ['direct','split']for d in sorted((root/k).iterdir()) if d.is_dir()]
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as e:list(e.map(run,pairs))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('jar',type=Path);p=a.parse_args();main(p.root,p.jar)
