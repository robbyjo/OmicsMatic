"""Freeze the public P227 source materials and independent validation inputs. Retain the existing GENCODE generation."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.request
import zipfile
ROOT=Path(__file__).resolve().parents[3] if len(Path(__file__).resolve().parents)>3 else Path.cwd()
sys.path.insert(0,str(ROOT/"tools/literature/biobambam2"))
from capture_references import pin, readback

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC11339615.1/"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6053nnn/"
GTEX="https://gtexportal.org/api/v2/expression/medianTranscriptExpression?datasetId=gtex_v8&gencodeId=ENSG00000114547.9&tissueSiteDetailId="
GENCODE={"file":"gencode.v31.annotation.gtf.gz","source":"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_31/gencode.v31.annotation.gtf.gz",
 "generation":"1796506961860080","bytes":42824232,"sha256":"35d4f6bfb36e771825e38efeee5357617433aae60ecb978d3a4e692aaac1143f",
 "uri":"gs://fhs-data/joehanes/omicsmatic/references/gviz/P153-P227-figures-v1/gencode.v31.annotation.gtf.gz"}
INPUTS={
"PMC11339615.1.pdf":(PMC+"PMC11339615.1.pdf","40fff8c0200c592e8ce8260ba9ba788fddc8dba9add6bf8b2cdfab721d72e098"),
"PMC11339615.1.xml":(PMC+"PMC11339615.1.xml","d165ba1089d13a8b926727262031abd04777a4339bac5cc802c4ad4cd502b313"),
"gr5.jpg":(PMC+"gr5.jpg","49c5dbc75562ed8b8e6d7306a76192459f6c44bae9f3a8bb328e48ef5b4467f1"),
"mmc1.pdf":(PMC+"mmc1.pdf","a1135985765890fef8ef0d5f1b90b97541c82f892b3f0714a612dc6aff497cd6"),
"mmc2.xlsx":(PMC+"mmc2.xlsx","26ddc08f99876a2c9e3ee36131e8ff4db96981207c7f6ceac0dc076dc6386ccb")}
for gsm,n,h in [("GSM6053295","46505","23ac8e9a1c6c8caf0df9e4bd93ab26e405539f0284e84538e55bca0866e04ea7"),
 ("GSM6053301","46514","470c3cde7a854a5d12370366932750c410901224583781bd82c4d5be62ff3465"),
 ("GSM6053305","46509","f444497b5cef844e9ef772c6855c680e7205026ec4a4ee05716f400c6a6ed9fc")]:
    INPUTS[gsm+".quant.sf.gz"]=(GEO+gsm+"/suppl/"+gsm+"_"+n+".homo-sapiens-96.salmonDGE.quant.sf.gz",h)
for t,h in [("Testis","bfd22fb15cbfb26a168783634031c893f41309fbfee20d22df9dfb65921467e7"),("Whole_Blood","b0cae560b6007f36570c38fee89616b3690b345970873ff3f34bbe785c1e2e28")]:
    INPUTS[t+"-ROPN1B-v8.json"]=(GTEX+t+"&itemsPerPage=250",h)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path);parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--prefix",default="gs://fhs-data/joehanes/omicsmatic/references/annotationhub/p227-v1")
    a=parser.parse_args();bundle=a.directory/"P227-public-references.zip";members=[]
    if a.out.exists():raise ValueError("Use a fresh output")
    with zipfile.ZipFile(bundle,"x") as z:
        for n,(url,h) in sorted(INPUTS.items()):
            p=a.directory/n
            if not p.exists():
                with urllib.request.urlopen(url) as g:p.write_bytes(g.read())
            b=p.read_bytes()
            if hashlib.sha256(b).hexdigest()!=h:raise ValueError(n)
            z.writestr(zipfile.ZipInfo(n,(1980,1,1,0,0,0)),b)
            members.append(dict(file=n,source=url,bytes=len(b),sha256=h))
    with zipfile.ZipFile(bundle) as z:
        for r in members:assert hashlib.sha256(z.read(r["file"])).hexdigest()==r["sha256"]
    b=pin(bundle,a.prefix+"/"+bundle.name)
    uri=GENCODE["uri"]+"#"+GENCODE["generation"]
    assert readback(uri)==(GENCODE["bytes"],GENCODE["sha256"])
    g=dict(**GENCODE,complete_generation_readback=True,restore="gcloud storage cp '"+uri+"' 'gencode.v31.annotation.gtf.gz'")
    with a.out.open("x") as f:json.dump(dict(status="PASS",references=[b,g],members=members,restore_members="Unzip the restored bundle in references/; verify every member SHA256."),f,indent=2);f.write("\n")

if __name__=="__main__":main()
