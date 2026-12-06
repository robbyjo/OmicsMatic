"""Read two original P146 files using byte ranges from the authors' Mendeley version 1 ZIP."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct
import zlib
import requests

URL='https://data.mendeley.com/public-api/zip/phvh82vd9g/download/1'
NAMES={'PUVA_signature_hdp_component.txt','clone_mutation_burden_pruned_maxVAF03.txt'}


def get_range(range_):
    with requests.get(URL,headers={'Range':'bytes='+range_},stream=True,timeout=120) as response:
        if response.status_code!=206:
            raise ValueError('Provider did not honor ZIP byte range')
        return response.content,response.headers['Content-Range']


def extract(out):
    tail,header=get_range('-65557');total=int(header.rsplit('/',1)[1]);end=tail.rfind(b'PK\x05\x06');assert end>=0
    directory=struct.unpack_from('<4s4H2LH',tail,end);n,size,start=directory[4:7]
    central,_=get_range(f'{start}-{start+size-1}');i=0;objects=[];listed=[]
    for _ in range(n):
        vals=struct.unpack_from('<4s6H3L5H2L',central,i);assert vals[0]==b'PK\x01\x02'
        names,extras,comments=vals[10:13];path=central[i+46:i+46+names].decode();name=path.rsplit('/',1)[-1]
        i+=46+names+extras+comments;listed.append(path)
        if name not in NAMES:continue
        offset=vals[16];compressed=vals[8];header_bytes,_=get_range(f'{offset}-{offset+29}')
        local=struct.unpack('<4s5H3L2H',header_bytes);assert local[0]==b'PK\x03\x04' and local[3]==vals[4]
        data_start=offset+30+local[-1]+local[-2];payload,_=get_range(f'{data_start}-{data_start+compressed-1}')
        if vals[4]==8:payload=zlib.decompress(payload,-15)
        else:assert vals[4]==0
        assert len(payload)==vals[9] and zlib.crc32(payload)&0xffffffff==vals[7]
        (out/name).write_bytes(payload)
        objects.append(dict(name=name,member=path,bytes=len(payload),sha256=sha256(payload).hexdigest(),crc32=f'{vals[7]:08x}'))
    assert i==len(central) and {r['name'] for r in objects}==NAMES
    return dict(url=URL,doi='10.17632/phvh82vd9g.1',archive_bytes=total,members=n,
                central_directory_sha256=sha256(central).hexdigest(),objects=objects,
                named_chain_files=sum('hdpout_' in s.lower() or 'posterior' in s.lower() for s in listed))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True);out=extract(a.out)
    (a.out/'P146-mendeley-sources.json').write_text(json.dumps(out,indent=2)+'\n')
