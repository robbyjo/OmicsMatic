"""Extract the published P242 FAME results and audit the supplied upstream release and input/output types."""
import argparse
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
import zipfile
import fitz

def sha(x):
    return hashlib.sha256(x).hexdigest()

def number(x):
    return None if x=="NA" else str(Decimal(re.sub(r"\s+","",x).replace("−","-").replace("⇥10","e").replace("×10","e")))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("xml","pdf","archive","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();xml=a.xml.read_bytes();pdf=a.pdf.read_bytes()
    if (sha(xml),sha(pdf))!=("35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a","f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"):
        raise ValueError("Paper sources changed")
    with a.archive.open("rb") as f:ash=hashlib.file_digest(f,"sha256").hexdigest()
    if ash!="09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36":raise ValueError("Wrong archive")
    with zipfile.ZipFile(a.archive) as z:
        member,=[n for n in z.namelist() if n.endswith("/FAME-cfdd03f.zip")]
        blob=z.read(member);csvs=[Path(n).name for n in z.namelist() if n.endswith(".csv")]
        with zipfile.ZipFile(io.BytesIO(blob)) as code:
            examples={n:dict(sha256=sha(code.read(n)),bytes=code.getinfo(n).file_size) for n in code.namelist() if n.startswith("FAME-cfdd03f/example/") and not n.endswith("/")}
    if sha(blob)!="b595f6721505aa22f541d06131bc3cc7807989e6f16345d5bd6e8c48e4e99f0c" or len(csvs)!=8:
        raise ValueError("Changed source software or result file count")
    tree=ET.fromstring(xml);tab=tree.find(".//table-wrap[@id='tbl1']")
    table1=[["".join(col.itertext()) for col in tr] for tr in tab.findall(".//tr")]
    null=[]
    for method,n,*cells in table1[1:]:
        if method!="FAME":continue
        m=[re.fullmatch(r"([\d.]+) \(([\d.]+)\)",val) for val in cells]
        if not all(m) or len(m)!=3:raise ValueError("Unexpected type I error table")
        null.append(dict(samples=int(n.replace(",","")),size=[dict(alpha=alp,mean=x[1],sd=x[2]) for alp,x in zip(["0.05","0.01","0.001"],m)]))
    with fitz.open(stream=pdf,filetype="pdf") as d:
        lines=d[26].get_text().splitlines();end=lines.index("(MAPIT)")
        if not any("FAME" in x for x in lines[end-6:end]):raise ValueError("Unexpected Table S12 header")
        cells=[s.strip() for s in lines[end+1:] if s.strip()]
    if len(cells)!=11*8 or [r["samples"] for r in null]!=[20000,50000,100000]:raise ValueError("Unexpected printed table shapes")
    leads=[]
    for i in range(0,len(cells),8):
        trait,snp,sme,quantile,chrom,unmasked,fame,mapit=cells[i:i+8]
        leads.append(dict(trait=trait,snp=snp,fame_p=number(fame),sme_p=number(sme),unmasked_sme_p=number(unmasked),mapit_subsample_p=number(mapit)))
    if len({(r["trait"],r["snp"]) for r in leads})!=len(leads):raise ValueError("Duplicate lead key")
    finite=[Decimal(r["fame_p"]) for r in leads if r["fame_p"] is not None]
    result=dict(status="PASS",xml_sha256=sha(xml),pdf_sha256=sha(pdf),archive_sha256=ash,embedded_source_member=member,
                embedded_source_sha256=sha(blob),embedded_examples=examples,genomewide_summary_csvs=csvs,
                calibrated_simulation_replicates=100,simulated_random_vectors=100,null_calibration=null,
                reported_total_runtime_days=38.4,runtime_basis="The authors measured per-SNP time on one core. The main text describes 38.4 days for FAME; the Figure 2 caption says total time was calculated using per-SNP time and access to 960 CPUs. This is an author projection, not an end-to-end run in this benchmark.",UKB_discovery_samples=349411,UKB_markers=543813,
                real_table="S12",real_table_pdf_physical_page=27,reported_selected_rows=leads,
                finite=len(finite),missing=len(leads)-len(finite),p_below_5e_8=sum(p<Decimal("5e-8") for p in finite),
                min_finite_p=str(min(finite)),scope="Table S12 contains author-reported selected-hit FAME results. The eight publicly deposited genome-wide files contain SME output. The original controlled UKB genotypes and individual trait vectors were unavailable.")
    with a.out.open("x",encoding="utf8") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":
    main()
