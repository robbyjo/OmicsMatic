"""Check original PanGenie, vcfbub, bgzip/tabix and bcftools against a packaged JAR.
Requires independent caller builds. All data in this verifier are synthetic.
"""
import argparse
import hashlib
import json
import shutil
import subprocess
import tempfile
import random
import gzip
from pathlib import Path

def fixture(d):
 rng=random.Random(247)
 dna=lambda n:''.join(rng.choices('ACGT',k=n))
 r=dna(46000)
 sites=[(1999,1,[dna(77)],'0|1','1|1'),(6000,86,[r[6000]],'0|0','1|1'),
        (12500,1,[dna(89),dna(93)],'2|1','0|2'),(25100,1,['A' if r[25100]!='A' else 'T'],'0|1','1|1'),
        (25123,1,[dna(62)],'1|1','0|1'),(37889,100,[r[37889]],'1|1','0|1')]
 (d/'ref.fa').write_text('>chr1\n'+r+'\n')
 header='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=46000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n'
 with (d/'input.vcf').open('w') as f:
  f.write(header)
  for pos,n,alt,a,b in sites:
   f.write(f"chr1\t{pos+1}\tv{pos}\t{r[pos:pos+n]}\t{','.join(alt)}\t.\tPASS\t.\tGT\t{a}\t{b}\n")
 for which in [0,1]:
  records=[]
  for h in [0,1]:
   s=r
   for pos,n,alt,a,b in reversed(sites):
    allele=int((a,b)[which].split('|')[h])
    if allele:s=s[:pos]+alt[allele-1]+s[pos+n:]
   for _ in range(9000):
    loc=rng.randrange(len(s)-150)
    records.append(s[loc:loc+150])
  rng.shuffle(records)
  name='sample'+str(which)
  fq=['@x'+str(i)+'\n'+seq+'\n+\n'+'I'*150+'\n' for i,seq in enumerate(records)]
  (d/(name+'.fq')).write_text(''.join(fq))
  for j in [0,1]:
   with gzip.open(d/(name+'-'+str(j+1)+'.fq.gz'),'wt') as f:f.write(''.join(fq[9000*j:9000*(j+1)]))


def sha(f):
 with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def stable(vcf):
 return b''.join(row for row in vcf.read_bytes().splitlines(keepends=True)
                 if not row.startswith((b'##fileDate=',b'##bcftools_mergeCommand=')))

def run(args,d,rc=0):
 result=subprocess.run(args,cwd=d,capture_output=True,timeout=240)
 if result.returncode!=rc:
  logs=[]
  if '--out' in args:
   folder=d/args[args.index('--out')+1]
   logs=[(f.name,f.read_text(errors='replace')[-350:]) for f in folder.glob('*.log')]
  raise AssertionError((args,result.returncode,result.stderr[-600:],logs[-3:]))
 if rc:assert (b'SKIP3' if rc==3 else b'FAIL2') in result.stderr
 return result.stdout

def check(d,a):
 fixture(d)
 def cli(op,name,args,rc=0):
  target=d/name
  run([a.java,'-jar',a.jar,'pangenie',op,*args,'--out',target,'--no-config'],d,rc)
  if rc==0 or name not in ('calls210X','calls302X'):
   assert json.loads((target/'analysis-status.json').read_text())['exit_code']==rc
  if rc==0:
   assert not (target/'run').exists()
   if op in ('index','genotype'):
    label,seconds,rss=(target/'resources.tsv').read_text().splitlines()[1].split('\t')
    assert label==op and float(seconds)>=0 and int(rss)>0
  elif name not in ('calls210X','calls302X'):
   assert not (target/'records.tsv').exists() and not (target/'result_genotyping.vcf').exists()
  return target
 profile=['--threads','2','--hash-size','1000000']
 graph=['--panel','input.vcf','--reference','ref.fa']
 opts=['-t','2','-e','1000000']
 panel=['-v','input.vcf','-r','ref.fa']
 rt=['--runtime',a.runtime302,'--release','3.0.2']
 run([a.direct302/'PanGenie-index',*panel,*opts,'-o','orig'],d)
 idx=cli('index','indexed',[*rt,*profile,*graph])
 assert sha(d/'orig_path_segments.fasta')==sha(idx/'panel_path_segments.fasta')
 for suffix in ['_UniqueKmersMap.cereal','_chr1_Graph.cereal','_chr1_kmers.tsv.gz']:
  assert (idx/('panel'+suffix)).stat().st_size>0 and (d/('orig'+suffix)).stat().st_size>0
 assert gzip.open(d/'orig_chr1_kmers.tsv.gz').read()==gzip.open(idx/'panel_chr1_kmers.tsv.gz').read()
 calls={}
 merges={}
 for rev,release,source,runtime in [('210','2.1.0',a.direct210,a.runtime210),('302','3.0.2',a.direct302,a.runtime302)]:
  assert not (source/'PanGenie').samefile(runtime/'PanGenie')
  prefix=['--release',release,'--runtime',runtime,*profile]+(graph if rev=='210' else ['--index',idx])
  names=[]
  files=[]
  for i,sample in enumerate(('X','Y')):
   tag=rev+sample
   stem='sample'+str(i)
   run([source/'PanGenie',*(panel if rev=='210' else ['-f','orig']),'-i',stem+'.fq','-s',sample,
        '-j','1',*opts,'-o','orig'+tag],d)
   reads=['--reads',stem+'.fq'] if i else ['--reads',stem+'-1.fq.gz','--reads2',stem+'-2.fq.gz']
   args=[*prefix,'--sample',sample,'--count-threads','1',*reads]
   path=cli('genotype','calls'+tag,args)
   names.append(path.name)
   ref=d/('orig'+tag+'_genotyping.vcf')
   raw=path/'result_genotyping.vcf'
   assert stable(ref)==stable(raw),tag
   assert sha(d/('orig'+tag+'_histogram.histo'))==sha(path/'result_histogram.histo')
   assert gzip.open(str(raw)+'.gz').read()==raw.read_bytes()
   indexed=run(['tabix',str(raw)+'.gz','chr1'],d)
   assert indexed==b''.join(x for x in raw.read_bytes().splitlines(keepends=True) if not x.startswith(b'#'))
   lines=(path/'records.tsv').read_text().splitlines()
   assert len(lines)==7
   for record,audit in zip(indexed.decode().splitlines(),lines[1:]):
    fields=record.split('\t')
    f=audit.split('\t')
    assert fields[:7]==f[:7] and fields[9].split(':')==f[-4:]
    info=dict(k.split('=',1)for k in fields[7].split(';'))
    assert [info.get(k,'.') for k in ('AF','UK','AK','MA','ID')]==f[7:12]
   native=cli('summarize','audit'+tag,['--sample',sample,'--vcf',ref])
   assert sha(native/'records.tsv')==sha(path/'records.tsv')
   if i==0:
    before=sha(raw)
    cli('genotype','calls'+tag,args,2)
    assert before==sha(raw) and json.loads((path/'analysis-status.json').read_text())['exit_code']==0
   run(['bgzip','-k',ref],d)
   run(['tabix','-p','vcf',str(ref)+'.gz'],d)
   files.append(ref.name+'.gz')
   calls[tag]=dict(records=len(lines)-1,audit_sha256=sha(path/'records.tsv'),
                   stable_sha256=hashlib.sha256(stable(ref)).hexdigest(),histogram_sha256=sha(path/'result_histogram.histo'))
  (d/'list.txt').write_text('\n'.join(names)+'\n')
  (d/'original.txt').write_text('\n'.join(files)+'\n')
  ref=d/('merged'+rev+'.vcf')
  run(['bcftools','merge','-l','original.txt','-O','v','-m','all','-o',ref],d)
  path=cli('merge','merged'+rev,['--list','list.txt'])
  assert stable(ref)==stable(path/'merged.vcf')
  rows=[s for s in ref.read_text().splitlines() if not s.startswith('#')]
  assert len(rows)==6
  for many in [False,True]:
   part='multiallelic' if many else 'biallelic'
   found=[s for s in (path/(part+'.vcf')).read_text().splitlines() if not s.startswith('#')]
   assert found==[s for s in rows if (',' in s.split('\t')[4])==many]
   assert len(found)==(1 if many else 5)
  merges[rev]=dict(stable_sha256=hashlib.sha256(stable(ref)).hexdigest(),map_sha256=sha(path/'bubble-map.tsv'))
 (d/'bad.txt').write_text('calls210X\ncalls302Y\n')
 cli('merge','mixed',['--list','bad.txt'],2)
 cli('genotype','unavailable',[*rt,'--sample','X','--index',idx,'--reads','absent.fq'],3)
 cli('index','wrong',['--release','2.1.0',*graph],2)
 wrong=d/'bad.vcf'
 wrong.write_text((d/'input.vcf').read_text().replace('0|1','0/1'))
 cli('index','unphased',[*rt,'--panel',wrong,'--reference','ref.fa'],2)
 with (idx/'panel_chr1_Graph.cereal').open('ab') as stream:stream.write(b'x')
 cli('genotype','changed',[*rt,'--sample','X','--index',idx,'--reads','sample0.fq'],2)
 graphfile=d/'graph.vcf.gz'
 with gzip.open(graphfile,'wt') as f:
  f.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400000>\n')
  f.write('##INFO=<ID=LV,Number=1,Type=Integer,Description="Level">\n##INFO=<ID=PS,Number=1,Type=String,Description="Parent">\n')
  f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
  for pos,id_,n,m,info in [(1,'oversize',100001,1,'LV=0'),(12,'child',1,1,'LV=1;PS=oversize'),
                          (200000,'limit',100000,1,'LV=0'),(310000,'largealt',1,100001,'LV=0')]:
   f.write(f"chr1\t{pos}\t{id_}\t{'A'*n}\t{'T'*m}\t.\tPASS\t{info}\n")
 expected=run([a.vcfbub,'-i',graphfile,'-l','0','-r','100000'],d)
 run([a.java,'-jar',a.jar,'svim-asm','filter','--stage','population','--vcf',graphfile,'--out','filter','--no-config'],d)
 assert (d/'filter/filtered.vcf').read_bytes()==expected
 return dict(calls=calls,merges=merges,graph_sha256=hashlib.sha256(expected).hexdigest(),
             controls=['occupied','unavailable','changed','mixed','wrong','unphased'])

def main():
 p=argparse.ArgumentParser(description=__doc__)
 for k in ['java','jar','direct210','direct302','runtime210','runtime302','vcfbub','out']:
  p.add_argument('--'+k,required=True,type=lambda x:Path(x).resolve())
 a=p.parse_args()
 if not __debug__ or a.out.exists():p.error('Use assertions and a new output file')
 assert sha(a.vcfbub)=='05a7df259f19139fd7a336a29812b6cdeab5a8ef1896b33ca2bdff0adc831b1e'
 with tempfile.TemporaryDirectory() as name:
  result=check(Path(name),a)
 result.update(jar_sha256=sha(a.jar),verifier_sha256=sha(Path(__file__)))
 with a.out.open('x') as f:json.dump(result,f,indent=2)

if __name__=='__main__':main()
