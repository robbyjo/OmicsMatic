import argparse,concurrent.futures,gzip,hashlib,json,os,struct,time,urllib.request
from pathlib import Path
import sys

def fetch(url, path, byte_range=None):
    for attempt in range(4):
        try:
            headers = {} if byte_range is None else {'Range':'bytes=%d-%d'%byte_range}
            with urllib.request.urlopen(urllib.request.Request(url,headers=headers),timeout=130) as response, path.open('wb') as out:
                if byte_range is not None:
                    assert response.status==206 and response.headers['Content-Range'].startswith('bytes %d-%d/'%byte_range)
                sha=hashlib.sha256()
                while data:=response.read(4*1024**2):
                    out.write(data)
                    sha.update(data)
                if byte_range: assert path.stat().st_size==byte_range[1]-byte_range[0]+1
            return sha.hexdigest()
        except Exception:
            if attempt==3: raise
            time.sleep(2**attempt)

def index(path,target):
    with gzip.open(path,"rb") as fp:
        version=fp.read(8)
        if version!=b"PX2.004\x01": raise ValueError("Expected a 4DN Pairix 004 index")
        n=struct.unpack("<I",fp.read(4))[0];lines=struct.unpack("<Q",fp.read(8))[0]
        fp.read(40)
        names=fp.read(struct.unpack("<I",fp.read(4))[0]).rstrip(b"\0").decode().split("\0")
        assert len(names)==n and target in names
        for name in names:
            lower=upper=None
            for _ in range(struct.unpack("<I",fp.read(4))[0]):
                bin_id,nchunks=struct.unpack("<II",fp.read(8));data=fp.read(16*nchunks)
                if name==target:
                    for a,b in struct.iter_unpack("<QQ",data):
                        lower=a if lower is None else min(lower,a)
                        upper=b if upper is None else max(upper,b)
            fp.read(8*struct.unpack("<I",fp.read(4))[0])
            if name==target:
                if lower is None or lower>=upper: raise ValueError("No live chunks for "+target)
                return lower,upper,lines

def run(root, chroms, maps_script, metadata_path):
    sys.path.insert(0,str(maps_script.parent))
    from study_pairs import http_range
    info=json.loads(metadata_path.read_bytes());filename=info['accession'];indexmeta=info['extra_files'][0]
    assert info['status']=='released' and indexmeta['status']=='released' and 'combined' in info['file_type']
    url=info['open_data_url'];dest=root/filename;dest.mkdir(exist_ok=True);ind=dest/(filename+'.px2')
    idxsha=hashlib.file_digest(ind.open('rb'),'sha256').hexdigest() if ind.exists() else fetch(url+'.px2',ind);assert ind.stat().st_size==indexmeta['file_size'] and hashlib.file_digest(ind.open('rb'),'md5').hexdigest()==indexmeta['md5sum']
    parts={}
    for chrom in chroms:
        lo,hi,lines=index(ind,chrom+'|'+chrom);start,last=lo>>16,hi>>16
        header=http_range(url,last,last+17);assert header[:4]==b'\x1f\x8b\x08\x04';end=last+struct.unpack_from('<H',header,16)[0]
        source=dest/(chrom+'.bgzf');partsha=fetch(url,source,(start,end))
        parts[chrom]=dict(filename=source.name,source_url=url,begin_virtual=lo,end_virtual=hi,source_index_lines=lines,begin_byte=start,end_byte_inclusive=end,bytes=source.stat().st_size,sha256=partsha)
    result=dict(accession=filename,source_url=url,source_md5=info['md5sum'],full_source_bytes=info['file_size'],index_url=url+'.px2',index_bytes=ind.stat().st_size,index_md5=indexmeta['md5sum'],index_sha256=idxsha,parts=parts)
    (dest/'ranges.json').write_text(json.dumps(result,indent=2)+'\n');print(filename,{k:v['bytes'] for k,v in parts.items()},flush=True)
    return result

def main():
    cli=argparse.ArgumentParser(description='Retrieve authenticated indexed chromosome-pair ranges from public 4DN data.')
    cli.add_argument('--study',type=Path,required=True);cli.add_argument('--maps-study-pairs',type=Path,required=True);cli.add_argument('--chromosomes',nargs='+',default=['chr1','chr21'])
    args=cli.parse_args();root=args.study;out=root/'ranges';out.mkdir(exist_ok=True)
    files=sorted(root.glob('4DNFI*.json')); assert len(files)==12
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(lambda f:run(out,args.chromosomes,args.maps_study_pairs,f),files))
    (root/'ranges.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main()
