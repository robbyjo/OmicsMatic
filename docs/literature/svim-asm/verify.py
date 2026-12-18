"""Compare the P109 plant workflows with original releases on deterministic synthetic data.
Use distinct direct and adapter environments on Linux. Requires samtools and bcftools on PATH.
No downloads. All test outputs are temporary except the requested JSON report.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile

def fixture(d):
 rng=random.Random(109)
 def dna(n):return ''.join(rng.choices('ACGT',k=n))
 seq=dna(32000)
 ins=dna(50)
 ref=d/'reference.fa'
 ref.write_text('>chr1\n'+'\n'.join(seq[i:i+80]for i in range(0,len(seq),80))+'\n')
 subprocess.run(['samtools','faidx',ref],check=True)
 for label,cigar,read in [
 ('h1','4000=90D6910=50I6000=49D14951=',seq[:4000]+seq[4090:11000]+ins+seq[11000:17000]+seq[17049:]),
 ('h2','4000=90D18910=80D8920=',seq[:4000]+seq[4090:23000]+seq[23080:]),
 ('blank','32000=',seq)]:
  record=[label,'0','chr1','1','60',cigar,'*','0','0',read,'*']
  data='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:32000\n'+'\t'.join(record)+'\n'
  bam=d/(label+'.bam')
  subprocess.run(['samtools','view','-b','-o',bam,'-'],input=data.encode(),check=True)
  subprocess.run(['samtools','index',bam],check=True)
 (d/'regions.bed').write_text('chr1\t0\t32000\n')
 (d/'short.bed').write_text('chr1\t2000\t8900\n')
def direct(d,home,mode,label,empty=False):
 bams=['blank.bam']if empty else ['h1.bam']+(['h2.bam']if mode=='diploid'else [])
 cmd=[home/'bin/svim-asm',mode,'--query_names','--interspersed_duplications_as_insertions','--min_sv_size','50','--sample','TEST',label,*bams,'reference.fa']
 r=subprocess.run(cmd,cwd=d,capture_output=True,timeout=120)
 out=d/label/'variants.vcf'
 assert r.returncode==0 and out.is_file(),r.stderr[-1000:]
 return out

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def table(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def status(out):return json.loads((out/'analysis-status.json').read_text())['status']
def run(a,d,opts,out,rc=0):
 r=subprocess.run([a.java,'-jar',a.jar,'svim-asm',*opts,'--out',out,'--no-config'],cwd=d,capture_output=True,timeout=320)
 path=d/out
 if r.returncode!=rc:
  tail=[(s.name,s.read_text(errors='replace')[-290:]) for s in path.glob('*.log') if s.stat().st_size]
  raise AssertionError((opts,r.returncode,r.stderr[-640:],tail[-3:]))
 if rc: assert (b'SKIP3' if rc==3 else b'FAIL2')in r.stderr
 return path

def stable(f):
 return b''.join(line for line in f.read_bytes().splitlines(keepends=True) if not line.startswith(b'##fileDate='))
def rows(f):
 if f.name.endswith('.gz'):return [l for l in gzip.open(f,'rt') if not l.startswith('#')]
 return [l for l in f.read_text().splitlines(keepends=True) if not l.startswith('#')]

def calls(a,d):
 checks={}
 original={}
 for release,home,runtime in [('1.0.2',a.earlier,a.runtime102),('1.0.3',a.direct,a.runtime103)]:
  assert not (home/'bin/svim-asm').samefile(runtime/'bin/svim-asm')
  for name in ['haploid','diploid','blank']:
   mode='haploid' if name=='blank' else name
   key=release+'-'+name
   f=direct(d,home,mode,'direct-'+key,name=='blank')
   opts=['call','--runtime',runtime,'--mode',mode,'--release',release,'--reference','reference.fa','--sample','TEST','--bam',
         'blank.bam' if name=='blank' else 'h1.bam']
   if mode=='diploid':opts+=['--bam2','h2.bam']
   path=run(a,d,opts,key)
   assert stable(f)==stable(path/'raw.vcf')
   raw=rows(f)
   assert raw==rows(path/'variants.vcf.gz')
   indexed=subprocess.check_output(['bcftools','view','-H','-r','chr1:1-32000',path/'variants.vcf.gz']).decode().splitlines()
   assert indexed==[line.rstrip()for line in raw]
   audit=table(path/'records.tsv')
   assert len(raw)==len(audit)=={'haploid':2,'diploid':3,'blank':0}[name]
   assert status(path)==('completed' if raw else 'NO_RESULT')
   for x,line in zip(audit,raw):
    s=line.strip().split('\t')
    info=dict(z.split('=',1) for z in s[7].split(';'))
    assert [x[k]for k in ('chrom','pos','id','svtype','end','svlen','filter','gt','reads')]==[
      s[0],s[1],s[2],info['SVTYPE'],info['END'],info['SVLEN'],s[6],s[9],info['READS']]
   if raw:
    assert [(x['pos'],x['svlen']) for x in audit[:2]]==[('4000','-90'),('11000','50')]
    if name=='diploid':assert [x['gt']for x in audit]==['1/1','1/0','0/1']
   assert (path/'sv-lengths.png').read_bytes().startswith(b'\x89PNG')
   assert not (path/'run').exists()
   z=sha(path/'raw.vcf')
   run(a,d,opts,key,2)
   assert z==sha(path/'raw.vcf')
   checks[key]=dict(records=len(raw),status=status(path),vcf_sha256_without_date=hashlib.sha256(stable(f)).hexdigest(),audit=sha(path/'records.tsv'))
   if release=='1.0.3':original[name]=f
   if name=='diploid' and release=='1.0.3':
    skip=run(a,d,opts+['--bam2-index','not-here.bai'],'skip-index',3)
    assert not (skip/'raw.vcf').exists()
    missing=run(a,d,opts[:-1]+['missing.bam'],'skip-bam',3)
    assert not (missing/'raw.vcf').exists()
    fail=run(a,d,opts[:-1]+['h1.bam'],'same-input',2)
    assert not (fail/'records.tsv').exists()
 return checks,original

def checked(args,d):
 r=subprocess.run(args,cwd=d,capture_output=True,timeout=180)
 if r.returncode:raise AssertionError((args,r.stderr[-750:]))
 return r.stdout

def benches(a,d,original):
 assert not (a.direct/'bin/truvari').samefile(a.benchmark/'bin/truvari')
 dup=d/'duplicate.vcf'
 hap=original['haploid']
 dup.write_text(hap.read_text()+rows(hap)[0])
 sources=dict(original,duplicate=dup)
 files={}
 for name,vcf in sources.items():
  t=d/(name+'.vcf.gz')
  checked(['bcftools','sort','-Oz','-o',t,vcf],d)
  checked(['bcftools','index','-t',t],d)
  files[name]=t
 checks={}
 for label,b,c,bed,expected in [
  ('forward','diploid','haploid','regions.bed',(2,2,1,0)),
  ('reverse','haploid','diploid','regions.bed',(2,2,0,1)),
  ('region','haploid','diploid','short.bed',(1,1,0,0)),
  ('empty','haploid','blank','regions.bed',(0,0,2,0)),
  ('multi','haploid','duplicate','regions.bed',(2,3,0,0))]:
  dest=d/('direct-bench-'+label)
  checked([a.direct/'bin/truvari','bench','-b',files[b],'-c',files[c],'--includebed',bed,'-o',dest,
    *'--pick multi -r 1000 -C 1000 -O 0.0 -p 0.0 -P 0.3 -s 50 -S 15 --sizemax 100000'.split()],d)
  v=json.loads((dest/'summary.json').read_text())
  assert tuple(v[k] for k in ['TP-base','TP-comp','FN','FP'])==expected,(label,v)
  path=run(a,d,['bench','--runtime',a.benchmark,'--base',files[b],'--comp',sources[c],'--regions',bed],'bench-'+label)
  other=path/'benchmark'
  assert json.loads((other/'summary.json').read_text())==v
  for key in ['tp-base','tp-comp','fn','fp']:
   f=key+'.vcf.gz'
   assert rows(other/f)==rows(dest/f)
  native=run(a,d,['metrics','--summary',dest/'summary.json'],'metrics-'+label)
  assert sha(path/'metrics.tsv')==sha(native/'metrics.tsv')
  metric,=table(path/'metrics.tsv')
  for k,x in metric.items():
   assert (x=='NA' if v[k] is None else float(x)==v[k]),(k,x,v)
  assert status(path)==status(native)==('NO_RESULT' if v['f1'] is None else 'completed')
  assert '--pick multi' in (path/'WARNINGS.md').read_text()
  checks[label]=dict(values=metric,status=status(path),metrics_sha256=sha(path/'metrics.tsv'))
 return checks

def graph(a,d):
 header=('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=40000000>\n'
         '##INFO=<ID=LV,Number=1,Type=Integer,Description="Level">\n'
         '##INFO=<ID=PS,Number=1,Type=String,Description="Parent">\n'
         '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
 vcf=d/'graph.vcf.gz'
 with gzip.open(vcf,'wt') as f:
  f.write(header)
  for pos,name,n,m,info in [
   (15,'short',1,1,'LV=0'),(20,'above',10000001,1,'LV=0'),(25,'rescued',1,2,'LV=1;PS=above'),
   (10000050,'equal',10000000,1,'LV=0'),(10000060,'nested',1,1,'LV=1;PS=equal'),
   (21000000,'longalt',1,100001,'LV=0'),(21000001,'child',1,2,'LV=1;PS=longalt'),
   (22000000,'atlimit',1,100000,'LV=0')]:
   f.write(f"chr1\t{pos}\t{name}\t{'A'*n}\t{'C'*m}\t.\tPASS\t{info}\n")
 first=d/'reference.vcf.gz'
 checks={}
 for stage,source in [('reference',vcf),('alleles',vcf),('both',first)]:
  opt=['-r','10000000'] if stage=='reference' else ['-a','100000']
  target=checked([a.vcfbub,'-i',source,'-l','0',*opt],d)
  if stage=='reference':
   with gzip.open(first,'wb') as f:f.write(target)
  out=run(a,d,['filter','--vcf',vcf,'--stage',stage],'filter-'+stage)
  result=out/'filtered.vcf'
  assert result.read_bytes()==target,(stage,len(target),result.stat().st_size,target[:350],result.read_bytes()[:350])
  ids=[l.split('\t')[2] for l in rows(result)]
  assert 'atlimit' in ids and 'above' not in ids
  assert ('rescued' in ids)==(stage!='both')
  checks[stage]=dict(ids=ids,sha256=sha(result))
 return checks

def main():
 p=argparse.ArgumentParser(description=__doc__)
 for k in ['java','jar','direct','earlier','runtime102','runtime103','benchmark','vcfbub','out']:
  p.add_argument('--'+k,type=lambda s:Path(s).resolve(),required=True)
 a=p.parse_args()
 if not __debug__:p.error('Enable Python assertions')
 if a.out.exists():p.error('Choose a new report file')
 assert sha(a.vcfbub)=='05a7df259f19139fd7a336a29812b6cdeab5a8ef1896b33ca2bdff0adc831b1e'
 with tempfile.TemporaryDirectory() as name:
  d=Path(name)
  fixture(d)
  calls_checked,original=calls(a,d)
  report=dict(jar_sha256=sha(a.jar),verifier_sha256=sha(Path(__file__)),vcfbub_sha256=sha(a.vcfbub),
              calls=calls_checked,benchmarks=benches(a,d,original),filters=graph(a,d))
 with a.out.open('x') as f:json.dump(report,f,indent=2)

if __name__=='__main__':main()
