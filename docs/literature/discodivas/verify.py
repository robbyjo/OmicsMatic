"""Compare distance interpolation with unmodified DiscoDivas.R on synthetic scores."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import subprocess
import tempfile
from pathlib import Path


def digest(file):
    with file.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def write(file, header, data):
    with file.open('w', encoding='utf8', newline='') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(header)
        writer.writerows(data)


def fixture(path, med):
    import random
    rng = random.Random(13205)
    samples = ["X%03d" % i for i in range(80)]
    header, *groups = list(csv.reader(med.open(),delimiter='\t'))
    pcs, scores = [], []
    for i, sample in enumerate(samples):
        mix = [rng.random()**3 for _ in groups]
        pc = [sum(float(row[k])*a for row,a in zip(groups,mix))/sum(mix)+rng.gauss(0,5)
              for k in range(1,len(header))]
        prs = [rng.gauss(0,1.4)+pc[0]*.00012+pc[2]*.00005+j*.7 for j in range(len(groups))]
        pcs.append([sample,*pc])
        scores.append([sample,*prs])
    write(path/'pcs.tsv',['IID',*header[1:]],pcs)
    write(path/'rev.tsv',['IID',*header[1:]],pcs[::-1])
    write(path/'scores.tsv',['IID']+[row[0] for row in groups],scores[::-1])
    for i, row in enumerate(groups):
        name = path/('trait'+str(i)+'.tsv')
        write(name,['IID','PRS'],[(r[0],r[i+1]) for r in scores[::-1]])
    return samples


def upstream(path, args, mode, pcs, name):
    cmd = [args.rscript,'--vanilla',args.source/'DiscoDivas.R','-m',args.source/'files/med.g1000.4pop.tsv',
           '-p',path/pcs,'--prs.list',','.join(str(p) for p in sorted(path.glob('trait*.tsv'))),
           '-s','IID,PRS','-A','1,0.9,1,1','--regress.PCA',mode,'-o',path/name]
    p = subprocess.run(cmd,cwd=path,capture_output=True,errors='replace')
    if p.returncode or not (path/(name+'.tsv.gz')).exists():
        raise RuntimeError(p.stderr[-800:]+p.stdout[-850:])
    def table(suffix):
        with gzip.open(path/(name+suffix), 'rt',encoding='utf-8-sig') as f:
            return list(csv.reader(f,delimiter='\t'))
    return table('.tsv.gz'),table('.coef.tsv.gz')


def compare(path,args):
    med = args.source/'files/med.g1000.4pop.tsv'
    sources = {name:digest(args.source/name) for name in ('DiscoDivas.R','files/med.g1000.4pop.tsv')}
    require(sources=={'DiscoDivas.R':'ba8925b5dd0e068a9af9c88c58e4798ac25c9d04554a9c510c7eb45322e6c4f5',
                      'files/med.g1000.4pop.tsv':'55b3f75cf27bdb0bbbb396540c60a3db94ba7b5dc3e130c8ae0533b9201f6b8b'},
            'Use the original files from ee8e5d996e6fc6ffaf04255e1cf0fa8ecce68524')
    samples = fixture(path,med)
    version = subprocess.check_output([args.rscript,'--vanilla','-e',
        'cat(as.character(packageVersion("data.table")))'],text=True).strip()
    def command(name,mode,reference=med,pcs='rev.tsv',code=0):
        folder = path/name
        cmd = [args.java,'-jar',args.jar,'discodivas','combine','--medians',reference,
               '--pcs',path/pcs,'--scores',path/'scores.tsv','--shrinkage','1,0.9,1,1',
               '--out',folder,'--no-config','--no-log']
        if mode:
            cmd.extend(['--mode',mode])
        sub = subprocess.run(cmd,capture_output=True,cwd=path,errors='replace')
        require(sub.returncode==code,(cmd,sub.returncode,sub.stderr[-500:]))
        if code:
            require(('SKIP3' if code==3 else 'FAIL2') in (sub.stdout+sub.stderr),'Missing diagnostic')
            require(not (folder/'scores.tsv').exists(),'Rejected result')
        return folder

    def read(file):
        with file.open(encoding='utf8') as f:
            return list(csv.reader(f,delimiter='\t'))
    def by_id(data):
        require(len(data)==len(samples)+1 and sorted(r[0] for r in data[1:])==samples,'Check IDs')
        return {r[0]:list(map(float,r[1:])) for r in data[1:]}
    def distance(data,ref,k):
        require(data[0]==ref[0],'Mismatched headers')
        obs,base = by_id(data),by_id(ref)
        errors = []
        for x in samples:
            require(len(obs[x])==len(base[x])==k,'Mismatched widths')
            errors.extend(abs(a-b) for a,b in zip(obs[x],base[x]))
        require(all(e<=1.e-10 for e in errors),'Numerical mismatch')
        return max(errors)

    adjusted,coefs = upstream(path,args,'TRUE','rev.tsv','refadj')
    folder = command('adjusted',None)
    score_error = distance(read(folder/'scores.tsv'),adjusted,1)
    weight_error = distance(read(folder/'coefficients.tsv'),coefs,4)
    # Check shuffled IDs independently. The source orders scores after merging.
    forward = command('forward','adjusted',pcs='pcs.tsv')
    reorder_error = distance(read(forward/'scores.tsv'),adjusted,1)

    raw,raw_weights = upstream(path,args,'FALSE','pcs.tsv','refraw')
    manual = [['IID','PRS']]
    inputs = by_id(read(path/'scores.tsv'))
    for x,w in by_id(raw_weights).items():
        manual.append([x,math.fsum(a*b for a,b in zip(w,inputs[x]))])
    formula = command('raw','raw-formula',pcs='pcs.tsv')
    raw_error = distance(read(formula/'scores.tsv'),manual,1)
    require('RAW FORMULA' in (formula/'WARNINGS.md').read_text(),'Missing discrepancy warning')
    raw_values = {row[0] for row in by_id(raw).values()}
    if version=='1.18.6.1':
        require(raw_values=={110.},'Investigate unexpected upstream unadjusted behavior')
    require(len({row[1] for row in manual[1:]})>1,'Degenerate manual comparison')
    invalid = read(path/'pcs.tsv')
    invalid[1][1:] = read(med)[1][1:]
    write(path/'equal.tsv',invalid[0],invalid[1:])
    command('zero_distance',None,pcs='equal.tsv',code=2)
    command('missing',None,reference=path/'absent.tsv',code=3)
    return dict(jar_sha256=digest(args.jar),source_sha256=sources,data_table=version,
                synthetic_individuals=len(samples),cohorts=4,pcs=10,coefficients=320,
                adjusted_max_error=score_error,coefficient_max_error=weight_error,reordered_max_error=reorder_error,
                raw_manual_max_error=raw_error,upstream_raw_unique=len(raw_values),
                upstream_raw_constant=next(iter(raw_values)) if len(raw_values)==1 else None,
                exit_checks=[0,2,3])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ['java','jar','rscript','source','out']:
        parser.add_argument('--'+key,required=True,type=lambda p:Path(p).resolve())
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as td:
        result = compare(Path(td),args)
    args.out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(result)
