"""Cross-check the three P023 baseline public ATAC runs against GEO, ENA and the source-lab delivery types."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

RUNS={"GSM8506788":["SRR30621812"],"GSM4706085":["SRR12368304","SRR12368305"]}
FIELDS=("run_accession","sample_accession","sample_title","sample_description","experiment_title","library_layout","library_strategy","submitted_ftp","submitted_bytes","submitted_md5","fastq_ftp","fastq_bytes","fastq_md5","read_count")
def get_or_restore(path,url):
    if not path.exists():path.write_bytes(urlopen(url,timeout=60).read())
    return path.read_bytes()
def describe(stage):
    output={}
    for geo,runs in RUNS.items():
        url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={geo}&targ=self&form=text&view=full"
        content=get_or_restore(stage/f"{geo}.soft",url)
        props={}
        for line in content.decode().splitlines():
            if line.startswith("!Sample_") and " = " in line:
                tag,value=line.split(" = ",1);props.setdefault(tag[8:],[]).append(value.strip())
        assert props["geo_accession"]==[geo]
        kept=["title","series_id","relation","data_processing","supplementary_file","supplementary_file_1"]
        row=dict(source=url,geo_metadata_sha256=hashlib.sha256(content).hexdigest(),geo={k:props[k] for k in kept if k in props},runs=[])
        biosample=next(p.rsplit("/",1)[-1] for p in props["relation"] if p.startswith("BioSample:"))
        for acc in runs:
            query=urlencode(dict(accession=acc,result="read_run",fields=",".join(FIELDS),format="json"))
            ena="https://www.ebi.ac.uk/ena/portal/api/filereport?"+query
            raw=get_or_restore(stage/(acc+".json"),ena);entry,=json.loads(raw)
            assert entry["run_accession"]==acc and entry["library_strategy"]=="ATAC-seq" and entry["library_layout"]=="PAIRED"
            assert entry["sample_accession"]==biosample and geo in entry["experiment_title"]
            row["runs"].append(dict(ena_query=ena,ena_sha256=hashlib.sha256(raw).hexdigest(),**entry))
        output[geo]=row
    return dict(status="PASS",study_pmcid="PMC12893915",samples=output,interpretation="SRR12368304 and SRR12368305 share the same baseline Jurkat biological sample. SRR30621812 is the wild-type/mock RPE1 control. GEO processed tracks are separate from the later study's reconstructed narrow peaks.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args()
    (a.stage/"STUDY-METADATA.json").write_text(json.dumps(describe(a.stage),indent=2)+"\n")
