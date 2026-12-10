"""Compare the window decoded from whole ENA CRAM against independently fetched indexed CRAM slices."""
from pathlib import Path
from urllib.request import Request,urlopen
from urllib.parse import quote
import os,gzip,json,subprocess,concurrent.futures,time
import argparse
parser=argparse.ArgumentParser();parser.add_argument('stage',type=Path);args=parser.parse_args();os.chdir(args.stage);d=Path('.')
r=next(x for x in json.loads((d/'ena.json').read_bytes()) if x['run_accession']=='ERR3524874')
url=quote(r['submitted_ftp'].split(';')[0],safe='/:')
index=[list(map(int,x.split())) for x in gzip.open('ERR3524874.cram.crai','rt')]
source_header=subprocess.check_output(['samtools','view','--no-PG','-H','ERR3524874.cram'],text=True)
names=[next(t[3:] for t in line.split('\t') if t.startswith('SN:')) for line in source_header.splitlines() if line.startswith('@SQ')]
chromosome_index=names.index('18')
chosen=[x for x in index if x[0]==chromosome_index and x[1]<=36000000 and x[1]+x[2]>=34000000]
assert len(chosen)>1
positions=sorted({x[3] for x in index}); start=chosen[0][3];next_container=positions.index(chosen[-1][3])+2
end=positions[next_container]-1
bounds=[(0,65535),(int(r['submitted_bytes'].split(';')[0])-400,int(r['submitted_bytes'].split(';')[0])-1)]
bounds.extend((i,min(i+1024*1024-1,end)) for i in range(start,end+1,1024*1024))
p=d/'chr18-sparse.cram'
with p.open('wb') as f:f.truncate(int(r['submitted_bytes'].split(';')[0]))
def get(b):
 a,z=b
 for k in range(10):
  try:
   req=Request(('http' if k%2==0 else 'https')+'://'+url,headers={'Range':f'bytes={a}-{z}','User-Agent':'OmicsMatic public capture reference'})
   with urlopen(req,timeout=30) as f:assert f.status==206 and f.getheader('Content-Range').startswith(f'bytes {a}-{z}/');v=f.read(z-a+2)
   assert len(v)==z-a+1
   with p.open('r+b') as out:out.seek(a);out.write(v)
   return
  except (OSError,AssertionError):
   if k==9:raise
   time.sleep(k+1)
with concurrent.futures.ThreadPoolExecutor(8) as ex:list(ex.map(get,bounds))
import shutil
shutil.copyfile('ERR3524874.cram.crai','chr18-sparse.cram.crai')
for input_name,output_name in [('ERR3524874.cram','full-source-window.bam'),('chr18-sparse.cram','window.bam')]:
 subprocess.run(['samtools','view','--no-PG','-T','reference.fa','-bh','-o',output_name,input_name,'18:34000000-36000000'],check=True)
 subprocess.run(['samtools','index',output_name],check=True)
import hashlib
def digest(path):
 with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert digest('full-source-window.bam')==digest('window.bam')
print('PASS',start,end,digest('window.bam'),flush=True)
