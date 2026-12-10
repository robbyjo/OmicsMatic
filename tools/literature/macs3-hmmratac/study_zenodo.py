import json,urllib.request,urllib.parse,zipfile,io,hashlib,zlib,re
from pathlib import Path
p=Path('.')
record='https://zenodo.org/api/records/17174974'
if not Path('zenodo.json').exists():
 with urllib.request.urlopen(record,timeout=60) as resp:Path('zenodo.json').write_bytes(resp.read())
j=json.loads(Path('zenodo.json').read_bytes());r=j['files'][0];u=r['links']['self'];size=r['size'];tail=size-600000
assert int(j['id'])==17174974 and size==7730808463 and r['checksum']=='md5:148ecd79c5601783ae0db7726f0c356a'
def byte_range(low,high):
 req=urllib.request.Request(u,headers={'Range':f'bytes={low}-{high}','User-Agent':'OmicsMatic data archive validation'})
 for attempt in range(4):
  try:
   with urllib.request.urlopen(req,timeout=60) as s:
    assert s.status==206 and s.headers['Content-Range']==f'bytes {low}-{high}/{size}'
    b=s.read(high-low+2);assert len(b)==high-low+1;return b
  except OSError:
   if attempt==3:raise
class RemoteZIP(io.RawIOBase):
 def __init__(self):self.pos=0;self.cached=[(tail,byte_range(tail,size-1))]
 def tell(self):return self.pos
 def seekable(self):return True
 def seek(self,pos,whence=0):self.pos=pos if whence==0 else self.pos+pos if whence==1 else size+pos;return self.pos
 def read(self,n=-1):
  start=self.pos;end=size if n<0 else min(start+n,size)
  if end<=start:return b''
  for lo,buf in self.cached:
   if lo<=start and end<=lo+len(buf):self.pos=end;return buf[start-lo:end-lo]
  buf=byte_range(start,end-1);self.pos=end;return buf
store=RemoteZIP()
with zipfile.ZipFile(store) as z:
 info=z.infolist();scripts=[x for x in info if x.filename.startswith('code/') and not x.is_dir()]
 low=min(x.header_offset for x in scripts);high=max(x.header_offset+x.compress_size+len(x.filename.encode())+500 for x in scripts)
 assert high-low<5000000
 store.cached.append((low,byte_range(low,high)))
 results=[]
 for x in scripts:
  b=z.read(x);t=b.decode(errors='replace')
  rows=[(i,line.strip()[:300]) for i,line in enumerate(t.splitlines(),1) if re.search(r'hmmratac|macs3|bowtie2|trim.?galore|cutadapt|filterdup|SRR30621812|SRR1236830[45]|[.]gappedPeak|[.]narrowPeak',line,re.I)]
  results.append(dict(member=x.filename,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),crc32=f'{x.CRC:08x}',matches=rows))
 inv=[x.filename for x in info]
 manifest=dict(status='PASS',doi=j['doi'],conceptdoi=j['conceptdoi'],archive_name=r['key'],archive_bytes=size,registered_checksum=r['checksum'],members=len(info),nonempty_author_scripts=len(scripts),code=results,all_peak_or_bed_members=[n for n in inv if re.search(r'[.](bed|narrowPeak|gappedPeak)([.]gz)?$',n,re.I)],potential_author_caller_outputs=[n for n in inv if re.search(r'hmmratac|[.](bam|bedpe|cram)([.]gz)?$',n,re.I)])
 Path('STUDY-ZENODO.json').write_text(json.dumps(manifest,indent=2)+'\n')
 print('counts',len(info),len(scripts),'codes',[x['member'] for x in results if x['matches']]);print('bed',len(manifest['all_peak_or_bed_members']),'potential',manifest['potential_author_caller_outputs'][:12])
