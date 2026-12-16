"""Restore named original study workbooks and export their populated, labelled source rows."""
from pathlib import Path
import argparse
import csv
import urllib.request,xml.etree.ElementTree as E,io,zipfile,re,hashlib
N={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
def get(pm,file,stage):
 url=f'https://pmc-oa-opendata.s3.amazonaws.com/{pm}.1/{file}'
 path=stage/file
 raw=path.read_bytes() if path.is_file() else urllib.request.urlopen(url,timeout=90).read()
 expected={'PMC11387196':'06a184d1ce1ad1d913afe58160086e8c2ae295c4ab4d84d51778cc34875545ee','PMC13083251':'bf44355a3c467e94794ebb82c8b3323ad055ee4591634eac52a208562276dd93'}[pm]
 assert hashlib.sha256(raw).hexdigest()==expected
 if not path.exists():path.write_bytes(raw)
 z=zipfile.ZipFile(io.BytesIO(raw)); doc=E.fromstring(z.read('xl/workbook.xml'));ss=[]
 if 'xl/sharedStrings.xml' in z.namelist():
  ss=[''.join(q.itertext()) for q in E.fromstring(z.read('xl/sharedStrings.xml'))]
 links={x.get('Id'):x.get('Target').lstrip('/') for x in E.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
 def it(name):
  key=next(x.get('{'+N['r']+'}id') for x in doc.findall('.//x:sheet',N) if x.get('name')==name)
  target=links[key];f=z.open(target if target.startswith('xl/') else 'xl/'+target)
  try:
   for _,r in E.iterparse(f,events=('end',)):
    if r.tag!='{'+N['x']+'}row':continue
    cells={}
    for q in r:
     if not q.tag.endswith('}c'):continue
     v=q.findtext('x:v','',N);t=q.get('t');cells[re.match(r'[A-Z]+',q.get('r')).group()]=ss[int(v)] if t=='s' and v else (''.join(q.find('x:is',N).itertext()) if t=='inlineStr' else v)
    yield int(r.get('r')),cells
    r.clear()
  finally:f.close()
 return [a.get('name') for a in doc.findall('.//x:sheet',N)],it,hashlib.sha256(raw).hexdigest()

def main(stage):
 stage.mkdir(parents=True,exist_ok=True)
 specs=[('PMC11387196','41588_2024_1884_MOESM4_ESM.xlsx',['ST9 Collapsing Models','ST10 Collapsing','ST7 ExWAS']),
        ('PMC13083251','41586_2025_10087_MOESM3_ESM.xlsx',['S1_phenotypes','S4_binary_variant_level','S14_binary_CNV_gene_level','S18_binary_CNVPTV_gene_level','S29_FDR'])]
 for pm,file,chosen in specs:
  names,rows,sha=get(pm,file,stage)
  for n in chosen:
   source=rows(n)
   _,header=next(source)
   with (stage/(n+'.tsv')).open('w',newline='',encoding='utf-8') as stream:
    writer=csv.writer(stream,delimiter='\t',lineterminator='\n');writer.writerow(header.values())
    for i,values in source:
     rec=[values.get(k,'') for k in header]
     if any(rec):writer.writerow(rec)

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--stage',type=Path,required=True)
 main(parser.parse_args().stage)
