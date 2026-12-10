"""Fetch the two original consortium-wide PAGE summary files in reproducible byte ranges."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import argparse
import re
import time
import urllib.request

BASE='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/'
FILES={'GCST008039':('WojcikG_PMID_platelets.gz',1110625591),'GCST008048':('WojcikG_PMID_T2D_bmi.gz',982210020)}
CHUNK=16*1024*1024

def download(dest):
    dest.mkdir(exist_ok=True);jobs=[];receipt={}
    for accession,(name,size) in FILES.items():
        url=BASE+accession+'/'+name;target=dest/(name+'.part')
        if (dest/name).exists():raise FileExistsError(dest/name)
        with target.open('ab') as f:f.truncate(size)
        for start in range(0,size,CHUNK):jobs.append((url,target,start,min(size,start+CHUNK)-1,size))
    def block(job):
        url,target,first,last,size=job
        marker=dest/(target.name+'.'+str(first))
        if marker.exists():
            with target.open('rb') as f:
                f.seek(first);actual=f.read(last-first+1)
            if hashlib.sha256(actual).hexdigest()==marker.read_text():return
        for attempt in range(12):
            try:
                req=urllib.request.Request(url,headers={'Range':f'bytes={first}-{last}','User-Agent':'OmicsMatic academic summary-statistics validation'})
                with urllib.request.urlopen(req,timeout=55) as res:
                    if res.status!=206 or res.headers.get('Content-Range')!=f'bytes {first}-{last}/{size}':raise ValueError('Invalid byte range')
                    payload=res.read(last-first+2)
                if len(payload)!=last-first+1:raise ValueError('Truncated range')
                with target.open('r+b') as f:f.seek(first);f.write(payload)
                marker.write_text(hashlib.sha256(payload).hexdigest());return
            except (OSError,ValueError):
                if attempt==11:raise
                time.sleep(min(15,2+attempt))
    with ThreadPoolExecutor(6) as ex:list(ex.map(block,jobs))
    for accession,(name,size) in FILES.items():
        f=dest/(name+'.part')
        with gzip.open(f,'rb') as gz:
            while gz.read(4*1024*1024):pass
        with f.open('rb') as inp:h=hashlib.file_digest(inp,'sha256').hexdigest()
        f.rename(dest/name)
        receipt[accession]={'bytes':size,'sha256':h,'source':BASE+accession+'/'+name,'gzip_crc_and_eof_verified':True}
    with (dest/'PAGE-SOURCES.json').open('x') as f:json.dump(receipt,f,indent=2);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);download(p.parse_args().output)
