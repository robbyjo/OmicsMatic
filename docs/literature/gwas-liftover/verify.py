"""Run independent reference checks on a packaged JAR. Use a new work directory."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O to enable all checks.")


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def command(label, *arguments, code=0):
    result = root / label
    p = subprocess.run([args.java, '-jar', args.jar, tool, *arguments, '--out', result,
                        '--no-config', '--no-log'],cwd=root,timeout=600,capture_output=True,text=True)
    assert p.returncode == code, (label,p.returncode,p.stderr)
    assert json.loads((result/'analysis-status.json').read_text())['exit_code'] == code
    if code:
        assert ('SKIP3' if code == 3 else 'FAIL2') in p.stderr
        assert not list(result.glob('*.tsv'))
    return result


def setup(*extra):
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('java','jar','work','receipt',*extra):
        parser.add_argument('--'+flag,type=lambda x: Path(x).resolve(),required=True)
    a = parser.parse_args()
    a.work.mkdir(parents=True)
    assert not a.receipt.exists()
    return a, a.work


def finish(**checks):
    report = dict(tool=tool,jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),exits=[0,2,3],**checks)
    with args.receipt.open("x",encoding="utf8") as f:
        print(json.dumps(report,indent=2),file=f)
    print(report)


from collections import Counter, defaultdict
from importlib.metadata import version
import gzip
import random
import pyfaidx
import pyliftover

tool = 'gwas-liftover'
args, root = setup('chain')
assert sha(args.chain) == '5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d'
assert version('pyliftover') == '0.4.1' and version('pyfaidx') == '0.8.1.3'


def tsv(name, header, rows):
    p = root/name
    with p.open('x',newline='',encoding='utf8') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
    return p


def check_points(label, chain, points, base):
    engine = pyliftover.LiftOver(str(chain))
    data = [(f'm{i}',chrom,zero+base,strand) for i,(chrom,zero,strand) in enumerate(points)]
    path = tsv(label+'.tsv',['id','chrom','pos','strand'],data)
    result = command(label,'points','--input',path,'--chain',chain,'--base',str(base))
    summary = read(result/'status.tsv')
    assert len(summary)==len(data)
    index = defaultdict(list)
    for hit in read(result/'mappings.tsv'):
        index[int(hit['row'])].append((hit['chrom'],int(hit['pos'])-base,hit['strand'],int(hit['score'])))
    counts = Counter()
    for i,((uid,chrom,pos,strand),reported) in enumerate(zip(data,summary),1):
        expected = engine.convert_coordinate(chrom,pos-base,strand)
        status = ('unknown-contig' if expected is None else 'unmapped' if not expected else
                  'unique' if len(expected)==1 else 'ambiguous')
        assert reported['status']==status and reported['id']==uid and int(reported['row'])==i
        assert sorted(index[i])==sorted(expected or []), (i,index[i],expected)
        assert [t[-1] for t in index[i]]==sorted([t[-1] for t in index[i]],reverse=True)
        counts[status]+=1
    return dict(counts)


# Both strands at alignment edges plus random sites across all canonical autosomes and X/Y.
rng = random.Random(823)
lengths = {}
points = []
with gzip.open(args.chain,'rt') as handle:
    for line in handle:
        if not line.startswith('chain '):
            continue
        _,_,chrom,size,_,start,end,*rest=line.split()
        if chrom in lengths or chrom not in {'chr'+str(x) for x in [*range(1,23),'X','Y']}:
            continue
        lengths[chrom]=int(size)
        for zero in [0,int(start),int(end)-1,int(size)-1]:
            points.extend([(chrom,zero,'+'),(chrom,zero,'-')])
assert len(lengths)==24
for chrom,length in sorted(lengths.items()):
    points.extend((chrom,rng.randrange(length),rng.choice('+-')) for _ in range(512))
points.append(('unknown',1,'+'))
real = check_points('real',args.chain,points,1)
small = root/'many.chain'
small.write_bytes(b'chain 10 chr1 20 + 2 10 chr2 30 + 5 12 3\n3 2 1\n3\n\n'
                  b'chain 900 chr1 20 + 3 8 chrX 50 - 9 14 4\n5\n\n')
multiple = check_points('multi',small,[(c,p,s) for p in range(20) for c in ['chr1','1'] for s in '+-'],0)
assert set(multiple)=={'unique','ambiguous','unmapped','unknown-contig'}

fa=root/'index.fa'
fa.write_bytes(b'>chr2\nACTGCTAC\nTGACTGAC\nATGCGTAA\n')
ref = pyfaidx.Fasta(str(fa),as_raw=True)
q = []
expected = []
for i in range(24):
    base = ref['chr2'][i:i+1]
    other = next(v for v in 'ACGT' if v!=base)
    strand = '-' if i%2 else '+'
    a,b = (other,base) if i%4>=2 else (base,other)
    if strand=='-':
        a,b = [v.translate(str.maketrans('ACGT','TGCA')) for v in (a,b)]
    q.append([f'v{i}','chr2',i+1,strand,a,b,.5,.25])
    expected.append((base,other,-.5 if i%4>=2 else .5,.75 if i%4>=2 else .25))
ref.close()
path = tsv('snv.tsv',['id','chrom','pos','strand','ref','alt','beta','eaf'],q)
res = command('alleles','alleles','--input',path,'--target',fa)
rows = read(res/'alleles.tsv')
assert [(r['ref'],r['alt'],float(r['beta']),float(r['eaf'])) for r in rows]==expected
# Integrate point projection and target lookup on the reverse chain and a multiple hit.
rev = root/'rev.fa'
rev.write_bytes(b'>chrX\n'+b'T'*50+b'\n>chr2\n'+b'A'*30+b'\n')
pyfaidx.Fasta(str(rev)).close()
x = tsv('combined.tsv',['id','chrom','pos','ref','alt'],[['a','chr1',6,'A','G'],['b','chr1',4,'A','G']])
d = command('combined','alleles','--input',x,'--target',rev,'--chain',small)
r,=read(d/'alleles.tsv')
assert (r['id'],r['ref'],r['alt'],r['action'])==('a','T','C','keep-complement')
assert [r['status'] for r in read(d/'status.tsv')]==['keep-complement','ambiguous']
command('missing','points','--input',path,'--chain',root/'absent.chain',code=3)
command('invalid','points','--input',path,'--chain',small,'--base','2',code=2)
finish(pyliftover=version('pyliftover'),pyfaidx=version('pyfaidx'),real_chain_sha256=sha(args.chain),
       human_chain=real,synthetic=multiple,reference_checks=len(expected),combined_checked=2)
