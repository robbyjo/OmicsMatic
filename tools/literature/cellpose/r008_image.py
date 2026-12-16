import io,urllib.request
class RangeFile(io.RawIOBase):
    def __init__(self, url, size):
        self.url,self.size,self.pos=url,size,0
    def seek(self, n, whence=0):
        self.pos=([0,self.pos,self.size][whence])+n
        return self.pos
    def tell(self): return self.pos
    def read(self, n=-1):
        n=min(self.size-self.pos, n if n>=0 else self.size)
        if n<=0:return b''
        lo=self.pos;hi=lo+n-1
        req=urllib.request.Request(self.url+'?range='+str(lo)+'-'+str(hi), headers={'User-Agent':'OmicsMatic-public-study/1.0','Range':'bytes='+str(lo)+'-'+str(hi)})
        with urllib.request.urlopen(req,timeout=90) as resp:
            if resp.status != 206 or resp.headers.get('Content-Range') != f'bytes {lo}-{hi}/{self.size}':
                raise ValueError('Unexpected byte range from source')
            b=resp.read(n+1)
        if len(b)!=n:raise ValueError('Short range')
        self.pos+=n
        return b

import argparse,hashlib,json,xml.etree.ElementTree as ET
from pathlib import Path
def extract(stage):
 import numpy as np
 import tifffile
 url='https://zenodo.org/api/records/10258578/files/s293_c001_v001_r001_reg006.ome.tiff/content'
 size=975434050
 class BufferedRange(RangeFile):
  def __init__(self):
   super().__init__(url,size)
   self.cache={}
   self.ranges=[]
  def read(self,n=-1):
   n=min(self.size-self.pos, n if n>=0 else self.size)
   if n<=0:return b''
   start=self.pos
   lo=start//131072*131072 if n<131072 else start
   hi=min(size,max(start+n,lo+131072)) if n<131072 else start+n
   if (lo,hi) not in self.cache:
    self.pos=lo;payload=super().read(hi-lo)
    self.cache[lo,hi]=payload
    self.ranges.append([lo,hi-1,hashlib.sha256(payload).hexdigest()])
   self.pos=start+n
   return self.cache[lo,hi][start-lo:start+n-lo]
  def readinto(self,b):
   dst=memoryview(b).cast('B'); data=self.read(len(dst));dst[:len(data)]=data;return len(data)
 r=BufferedRange()
 with tifffile.TiffFile(r,name='region006.ome.tiff') as t:
  meta=t.ome_metadata
  if meta:(stage/'region006-ome.xml').write_text(meta)
  pix=next((n for n in ET.fromstring(meta).iter() if n.tag.endswith('}Pixels')),None) if meta else None
  candidates=[c.get('Name','') for c in pix if c.tag.endswith('}Channel')] if pix is not None else []
  page0=t.pages[0]
  print('first page',page0.shape,len(t.pages),[(name,str(page0.tags[name].value)[:180]) for name in ('ImageDescription','XResolution','YResolution','ResolutionUnit') if name in page0.tags],flush=True)
  # Channel roster from the original data release, verified against the OME channel count.
  names=(stage/'channelnames.csv').read_text().strip().splitlines()
  print('OME channels',len(candidates),'original first seven entries',names[:7],flush=True)
  idx=next(i for i,v in enumerate(names) if v.strip().strip('"').lower().replace(' ','')=='dapi2')
  assert len(names)==len(t.pages) and (not candidates or len(names)==len(candidates))
  data=t.pages[idx].asarray()
  assert data.dtype==np.uint16 and data.ndim==2
  h,w=data.shape;y,x=(h-1024)//2,(w-1024)//2
  crop=np.ascontiguousarray(data[y:y+1024,x:x+1024])
  tifffile.imwrite(stage/'region006-DAPI2-center.tif',crop,metadata=None)
  summary=dict(source=url,source_bytes=size,shape=list(data.shape),channel_index0=idx,channel=names[idx],
    channels=len(names),dtype=str(data.dtype),ome_pixel_size=({k:v for k,v in pix.attrib.items() if 'Physical' in k} if pix is not None else {}), tif_resolution={k:str(page0.tags[k].value) for k in ('XResolution','YResolution','ResolutionUnit') if k in page0.tags},
    top_left_xy=[x,y],crop_shape=list(crop.shape),intensity_min=int(crop.min()),intensity_max=int(crop.max()),
    pixel_sha256=hashlib.sha256(crop.tobytes()).hexdigest(),source_range_0based_inclusive_sha256=r.ranges)
  (stage/'image-source.json').write_text(json.dumps(summary,indent=2)+'\n')

if __name__=='__main__':
 parser=argparse.ArgumentParser(description='Extract the central 1024×1024 crop from public CODEX region006 DAPI2.')
 parser.add_argument('private_directory',type=Path);extract(parser.parse_args().private_directory)
