"""Run the unmodified P174 MethylDackel 0.5.2 build on deposited human WGBS alignments."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workspace',type=Path);p.add_argument('executable',type=Path);args=p.parse_args()
    root=args.workspace.resolve();exe=args.executable.resolve()
    assert subprocess.check_output([exe,'--version'],text=True).strip()=='0.5.2 (using HTSlib version 1.11)'
    direct=root/'direct';direct.mkdir(exist_ok=True)
    (root/'human/regions.bed').write_text('chr1\t10000\t16000\nchr1\t20000\t30000\nchr1\t35000\t45000\n')
    profiles=[]
    for chrom in ('chr1','chr21'):
        ref=str(root/f'human/{chrom}.fa');bam=str(root/f'human/{chrom}.bam')
        for case,cmd in [('default',['extract','-o','calls',ref,bam]),
                ('all',['extract','--CHG','--CHH','-o','calls',ref,bam]),
                ('integrated-merge',['extract','--mergeContext','--CHG','--CHH','-o','calls',ref,bam]),
                ('mbias',['mbias','--txt',ref,bam,'bias']),
                ('per-read',['perRead','-o','per-read.tsv',ref,bam])]:
            profiles.append((chrom+'-'+case,cmd))
        for context in ('CpG','CHG','CHH'):
            profiles.append((chrom+'-merge-'+context,['mergeContext','-o','merged.bedGraph',ref,str(direct/(chrom+'-all')/('calls_'+context+'.bedGraph'))]))
    ref=str(root/'human/chr1.fa');bam=str(root/'human/chr1.bam');bed=str(root/'human/regions.bed')
    profiles.extend([
        ('chr1-restricted',['extract','-q','20','-p','15','-d','2','-@','2','--CHG','--CHH','-l',bed,'-o','calls',ref,bam]),
        ('chr1-keep',['extract','--keepDupes','--keepSingleton','--keepDiscordant','--OT','5,0,0,0','-r','chr1:10001-45000','-o','calls',ref,bam]),
        ('chr1-methylkit',['extract','--methylKit','--CHG','--CHH','-o','calls',ref,bam]),
        ('chr1-bias-filtered',['mbias','--txt','--noSVG','--CHG','--CHH','-q','15','-l',bed,ref,bam,'bias']),
        ('chr1-read-filtered',['perRead','-l',bed,'-q','20','-p','15','-F','0xD00','-o','per-read.tsv',ref,bam])
    ])
    result={}
    for case,cmd in profiles:
        out=direct/case;out.mkdir()
        with (out/'stdout.log').open('w') as stdout,(out/'stderr.log').open('w') as stderr:
            process=subprocess.run([exe,*cmd],cwd=out,stdout=stdout,stderr=stderr,timeout=300)
        if process.returncode:raise ValueError((case,process.returncode))
        if cmd[0]=='mbias':(out/'stdout.log').rename(out/'mbias.tsv')
        products={f.name:{'sha256':sha(f),'bytes':f.stat().st_size} for f in out.iterdir() if not f.name.endswith('.log')}
        assert products,case
        result[case]=products
    report=dict(status='PASS',version='0.5.2',htslib='1.11',profiles=result,
       populations='Public GM12878 whole-genome bisulfite sequencing. No P174 patient reads.')
    (root/'ORIGINAL-DIRECT.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print('profiles',len(result),'products',sum(map(len,result.values())))

if __name__=='__main__':main()
