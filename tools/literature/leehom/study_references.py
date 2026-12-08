"""Verify immutable publisher supplements and public archive catalog snapshots by whole-generation readback."""
import argparse,importlib.util,json
from pathlib import Path
from urllib.parse import urlencode
B="gs://fhs-data/joehanes/omicsmatic/references/"
K="kin/published-supplements-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/"
FILES=[("P025-notes.pdf","41586_2024_8420_MOESM1_ESM.pdf","PMC11839475.1","1796545223610986"),("P025-tables.xlsx","41586_2024_8420_MOESM3_ESM.xlsx","PMC11839475.1","1796545042860276"),("P025-additional-tables.xlsx","41586_2024_8420_MOESM4_ESM.xlsx","PMC11839475.1","1796545214777245"),("P071-notes.pdf","41586_2025_9799_MOESM1_ESM.pdf","PMC12711557.1","1796545239932083"),("P071-tables.xlsx","41586_2025_9799_MOESM3_ESM.xlsx","PMC12711557.1","1796545231958600")]
FIELDS={"p025-ena.json":"run_accession,sample_accession,sample_alias,library_name,library_strategy,library_layout,submitted_format,submitted_ftp,submitted_bytes,fastq_ftp,fastq_bytes,read_count,base_count,experiment_title","p025-submitted-md5.json":"run_accession,submitted_ftp,submitted_bytes,submitted_md5"}
def verify(stage,helper,existing=None):
    sp=importlib.util.spec_from_file_location("gcs",helper);g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
    items=[(local,B+K+fn,PMC+pmc+"/"+fn,gen,"Published Nature supplement.") for local,fn,pmc,gen in FILES]
    items.append(("p071-md5sum.txt",B+"kin/HRA008688/md5sum.txt","https://download.cncb.ac.cn/gsa-human/HRA008688/md5sum.txt","1796546577148269","Public GSA-Human archive file inventory, HRA008688."))
    for local,cols in FIELDS.items():
        url="https://www.ebi.ac.uk/ena/portal/api/filereport?"+urlencode(dict(accession="PRJEB78725",result="read_run",fields=cols,format="json"))
        items.append((local,B+"leehom/PRJEB78725-catalog-v1/"+local,url,None,"Public ENA catalog for the Ranis study."))
    records=[]
    for i,(local,uri,url,gen,credit) in enumerate(items):
        if existing:gen=existing["objects"][i]["generation"]
        records.append(g.pin(g.session(),stage,uri,local,url,credit,gen))
    return dict(status="PASS",objects=records,scope="Eight immutable public metadata and supplement objects, each verified by hashing the entire selected object generation. Individual study reads are held privately.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("helper",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();r=verify(a.root,a.helper)
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
