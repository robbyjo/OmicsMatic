"""Check the Linux GCTB adapter on a new synthetic full-LD fixture."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(jar,provider,folder,kind):
    d=folder
    dest=d/('check-'+kind)
    def run(exe,prefix,expected,name):
        path=d/name
        p=subprocess.run(['java','-jar',str(jar),'sbayess','fit','--gctb',str(exe),'--ldm',str(prefix),
                          '--summary',str(d/'test.ma'),'--chain-length','1200','--burn-in','200','--seed','342',
                          '--out',str(path),'--no-config','--no-log'],env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'),
                         cwd=d,capture_output=True,timeout=180)
        assert p.returncode==expected,(p.returncode,p.stderr[-520:])
        assert (path/'WARNINGS.md').is_file()
        if expected:
            assert not (path/'parameters.tsv').exists() and ("SKIP3" if expected==3 else "FAIL2") in p.stderr.decode()
    run(provider,d/'mat.ldm.full',0,dest.name)
    run(d/'absent',d/'mat.ldm.full',3,dest.name+'-skip')
    run(d/'test.ma',d/'mat.ldm.full',2,dest.name+'-invalid')
    hashes={}
    for ext in ['parRes','snpRes','skepticalSNPs']:
        hashes[ext]=sha(dest/('fit.'+ext))
        assert hashes[ext]==sha(d/('ref.'+ext)),ext
    assert "9 skeptical" in (dest/'WARNINGS.md').read_text()
    params=list(csv.DictReader((dest/'parameters.tsv').open(),delimiter='\t'))
    assert len(params)==7
    for line,est in zip((d/'ref.parRes').read_text().splitlines()[1:],params):
        key,mean,sd=line.split()
        assert (key,float(mean),float(sd))==(est['parameter'],float(est['mean']),float(est['sd']))
    return dict(jar_sha256=sha(jar),provider_sha256=sha(provider),source_hashes=hashes,posterior_rows=len(params),
                status_codes=[0,3,2],markers=400,skeptical=9)

def check(jar, g, d):
    if sha(g) != "649123c2fefacc23aa71c6537c9226b5a69f06f6045863672118009cbe680346":
        raise ValueError("Use the official GCTB 2.5.5 Linux binary")
    d.mkdir(mode=0o700)
    def model(*args):
        subprocess.run([g,*args],cwd=d,check=True,timeout=180,
                       env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1"))
    r=random.Random(17243)
    N=1100;M=400
    with open(d/'test.bed','wb') as bed,open(d/'test.bim','w') as bim,open(d/'test.fam','w') as fam,open(d/'test.ma','w') as ma:
        bed.write(b'\x6c\x1b\x01')
        for i in range(N):print(f'F{i} S{i} 0 0 1 1',file=fam)
        print('SNP A1 A2 freq b se p N',file=ma)
        for j in range(M):
            print(1,f'rs{j+1}',0,100000+1000*j,'A','G',file=bim)
            f=r.uniform(.11,.49)
            y=[int(r.random()<f)+int(r.random()<f) for i in range(N)]
            bed.write(bytes(sum([3,2,0][y[i+a]]<<(2*a) for a in range(4)) for i in range(0,N,4)))
            f=sum(y)/(2*N)
            se=1/math.sqrt(N*2*f*(1-f));z=r.gauss(0,1)+((1 if j%4==0 else -1)*3.0 if j%9==0 else 0)
            print(f'rs{j+1}','A','G','%.8f'%f,'%.10f'%(z*se),'%.10f'%se,'%.12g'%math.erfc(abs(z)/math.sqrt(2)),N,file=ma)
    model('--bfile','test','--make-full-ldm','--out','mat')
    model('--sbayes','S','--ldm','mat.ldm.full','--gwas-summary','test.ma','--chain-length','1200','--burn-in','200','--seed','342','--out','ref')
    print(json.dumps(compare(jar,g,d,"jar"),indent=2))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    for flag in ("jar","gctb","work"):
        parser.add_argument("--"+flag,required=True,type=Path)
    opt = parser.parse_args()
    check(opt.jar.resolve(),opt.gctb.resolve(),opt.work.resolve())
