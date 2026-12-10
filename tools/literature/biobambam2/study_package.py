"""Exercise all three historical 2.0.79 packaged stages and the native clipping operation."""
import argparse
import hashlib
from pathlib import Path
import subprocess

def main():
    p=argparse.ArgumentParser()
    for x in ('jar','source-bin','panel','direct','out'):p.add_argument('--'+x,type=Path,required=True)
    p.add_argument('--jar-sha',required=True)
    a=p.parse_args()
    with a.jar.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==a.jar_sha
    a.out.mkdir()
    commands=[('find','find-original',a.panel/'raw.name.bam',[]),('clip','clip-original',a.direct/'tagged.bam',[]),
              ('native','clip',a.direct/'tagged.bam',[]),
              ('mark','mark-original',a.panel/'aligned.name.bam',['--engine','study-stream','--threads','24'])]
    for name,op,bam,options in commands:
        args=['java','-jar',str(a.jar),'biobambam2',op,'--bam',str(bam)]
        if op!='clip':args.extend(['--version','2.0.79','--bin-dir',str(a.source_bin),'--level','0'])
        args.extend([*options,'--out',str(a.out/name)])
        with (a.out/(name+'.log')).open('wb') as log:subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
    subprocess.run(['python3','-B',str(Path(__file__).with_name('study_compare.py')),'--panel',str(a.panel),'--direct',str(a.direct),
                    '--original-tagged',str(a.out/'find'/'reads.bam'),'--original-clipped',str(a.out/'clip'/'reads.bam'),
                    '--native-clipped',str(a.out/'native'/'clipped.bam'),'--original-marked',str(a.out/'mark'/'reads.bam'),'--original-sorted',str(a.out/'mark'/'sorted.bam'),'--original-metrics',str(a.out/'mark'/'metrics.txt'),'--out',str(a.out/'comparison.json')],check=True)
    import json
    payload=json.loads((a.out/'comparison.json').read_bytes());payload['jar_sha256']=a.jar_sha
    (a.out/'comparison.json').write_text(json.dumps(payload,indent=2)+'\n')

if __name__=='__main__':main()
