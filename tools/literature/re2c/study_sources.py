"""Read the published workbook and select released lead loci plus a coordinate-defined genome-wide sample."""
import argparse,collections,concurrent.futures,csv,gzip,hashlib,io,json,os,re,zipfile,zlib
from pathlib import Path
from xml.etree import ElementTree as E
from study_range import RemoteZip
BASE='https://humandbs.dbcls.jp/files/hum0197/hum0197.v31.MS-gwas.v1.zip'
CAT='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST003001-GCST004000/GCST003566/GCST003566_buildGRCh37.tsv.gz'
def sheets(path):
    with zipfile.ZipFile(path)as f:
        ss=[''.join(x.itertext()) for x in E.fromstring(f.read('xl/sharedStrings.xml'))]
        out={}
        for i in range(1,14):
            root=E.fromstring(f.read(f'xl/worksheets/sheet{i}.xml'));rows=[]
            for row in root.findall('.//{*}row'):
                fields={}
                for c in row.findall('{*}c'):
                    v=c.findtext('{*}v');k=re.sub(r'\d+','',c.get('r'))
                    if v is not None:fields[k]=ss[int(v)]if c.get('t')=='s'else v
                rows.append(fields)
            out[i]=rows
    return out
class HashReader:
    def __init__(self,f):
        self.f=f;self.sha=hashlib.sha256();self.md5=hashlib.md5();self.bytes=0
    def read(self,n=-1):
        b=self.f.read(n);self.sha.update(b);self.md5.update(b);self.bytes+=len(b);return b
def main(root):
    root=root.resolve();ref=root/'refs';d=root/'source-slices';d.mkdir(exist_ok=True)
    wb=next(ref.glob('*MOESM3_ESM.xlsx'));tables=sheets(wb);bypos=set();ids=set()
    for i in range(2,8):
        for r in tables[i]:
            if r.get('A','').startswith('rs')and re.match(r'^(?:Chr\. )?\d+:\s*[\d,]+$',r.get('B',''),re.I):
                c,p=re.sub(r'^Chr\. ','',r['B'],flags=re.I).replace(',','').replace(' ','').split(':');bypos.add((c.encode(),int(p)));ids.add(r['A'].encode())
    assert len(bypos)>155;print('known loci',len(bypos),flush=True)
    # Filenames contain the ancestry immediately before the _meta.hg19 suffix.
    with zipfile.ZipFile(RemoteZip(BASE))as z:members={re.search(r'\.([A-Za-z]+)_meta\.hg19\.tsv.gz$',n)[1]:n for n in z.namelist()if n.endswith('.tsv.gz')}
    def extract(key):
        receipt=d/(key+'.json')
        if receipt.exists():return json.loads(receipt.read_bytes())
        dest=d/(key+'.tsv')
        if key=='Andlauer':
            source_file=ref / CAT.rsplit('/', 1)[-1]
            if source_file.is_file():
                r=source_file.open('rb');source_info=dict(url=CAT,compressed_bytes=source_file.stat().st_size)
            else:
                try:r=RemoteZip(CAT)
                except OSError:r=RemoteZip(CAT.replace('https:', 'http:', 1))
                source_info=dict(url=CAT,transport_url=r.url,etag=r.tag,compressed_bytes=r.size)
            h=HashReader(r)
        else:
            r=RemoteZip(BASE);z=zipfile.ZipFile(r);member=z.getinfo(members[key]);h=HashReader(z.open(member));source_info=dict(url=BASE,member=member.filename,archive_bytes=r.size,etag=r.tag,member_crc32=format(member.CRC,'08x'),compressed_bytes=member.file_size)
        g=gzip.GzipFile(fileobj=h);header=g.readline();kept=0;n=0;ids_found=0;genome=0
        with dest.open('wb')as f:
            f.write(header)
            for ln in g:
                n+=1
                if key=='Andlauer':rs,chr_,pos,_=ln.split(b'\t',3);known=rs in ids
                else:chr_,pos,_=ln.split(b'\t',2);known=False
                if not pos.isdigit():continue
                pos=int(pos);known=known or (chr_,pos)in bypos;sample=pos%32749==0
                if known or sample:f.write(ln);kept+=1;ids_found+=known;genome+=sample
        assert h.bytes==source_info['compressed_bytes']
        if key=='Andlauer':assert h.md5.hexdigest()=='94cb16f77c4bd11a292733a1e7eb5773'
        else:z.close()
        result=dict(dataset=key,rows_scanned=n,rows_retained=kept,release_lead_coord_or_rsid_rows=ids_found,coordinate_sample_rows=genome,source_member_sha256=h.sha.hexdigest(),source_member_md5=h.md5.hexdigest(),source_slice_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),**source_info)
        receipt.write_text(json.dumps(result,indent=2)+'\n');print(key,n,kept,flush=True);return result
    with concurrent.futures.ThreadPoolExecutor(max_workers=5)as pool:records=list(pool.map(extract,sorted([*members,'Andlauer'])))
    (root/'STUDY-SOURCES.json').write_text(json.dumps(dict(status='PASS',original_workbook_sha256=hashlib.sha256(wb.read_bytes()).hexdigest(),original_supplement_sheets=len(tables),selected_original_lead_coordinates=len(bypos),systematic_sampling='All original Tables S2–S7 lead coordinates/IDs plus positions divisible by 32749 from each original source. Each source entry was read completely. Additional rows at triallelic positions remain distinct.',records=records),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
