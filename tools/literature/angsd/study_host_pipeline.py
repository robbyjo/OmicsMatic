"""Check the P002 human-only ANGSD workflow and the availability of separated human X input."""
import argparse,csv,hashlib,io,json,re
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import urlencode
import requests
COMMIT="10bfbdff86607f816c4e1819e8ede0f5f00ea2ac"
ROOT="https://raw.githubusercontent.com/nf-core/eager/"+COMMIT+"/"
def sha(data):return hashlib.sha256(data).hexdigest()
def source(path):
    r=requests.get(ROOT+path,timeout=40);r.raise_for_status();return r.content
def audit(stage):
    base=stage/"ref";base.mkdir(exist_ok=True)
    main=source("main.nf");lines=main.decode().splitlines()
    cmd=[(i+1,l.strip()) for i,l in enumerate(lines) if " -iCounts 1" in l or l.strip().startswith("contamination -a ")];assert len(cmd)==2
    assert "5000000-154900000 -doCounts 1 -iCounts 1 -minMapQ 30 -minQ 30" in cmd[0][1] and "HapMapChrX.gz" in cmd[1][1]
    snippet="\n".join(r[1] for r in cmd)+"\n";(base/"eager-human-angsd.nf.txt").write_text(snippet)
    readme=source("assets/angsd_resources/README");(base/"eager-human-reference.txt").write_bytes(readme)
    wrap=source("bin/print_x_contamination.py");(base/"eager-print-x-contamination.py").write_bytes(wrap)
    assert all(f"Method{k}_{m}_estimate" in wrap.decode() for k in [1,2] for m in ["MOM","ML"])
    panel=source("assets/angsd_resources/HapMapChrX.gz")
    assert sha(panel)=="ac4e7f8a3d3600662edd8b3e4de54f7d2cf854bff114bc96e534c6a50d9cabf4"
    assert (base/"HapMapChrX.gz").read_bytes()==panel
    # Catalog metadata only; inspect the availability of a separately identified human chromosome-X object.
    url="https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJEB62879"
    r=requests.get(url,timeout=45);r.raise_for_status();items=list(csv.DictReader(io.StringIO(r.text)))
    assert {x["BioProject"] for x in items}=={"PRJEB62879"}
    human=[x for x in items if x["TaxID"]=="9606"]
    api="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    search=requests.get(api+"esearch.fcgi",params=dict(db="sra",term="PRJEB62879[BioProject]",retmax=100,retmode="json"),timeout=35)
    search.raise_for_status();hits=search.json()["esearchresult"];assert int(hits["count"])==len(hits["idlist"])
    details=requests.get(api+"efetch.fcgi",params=dict(db="sra",id=",".join(hits["idlist"]),retmode="xml"),timeout=60)
    details.raise_for_status();runs=ET.fromstring(details.content).findall(".//RUN_SET/RUN")
    assert {x.get("accession") for x in runs}=={x["Run"] for x in items}
    original=[f for run in runs for f in run.findall(".//SRAFile") if f.get("supertype")=="Original"]
    tagged=[f for f in original if re.search(r"(?:chr[_-]?x|chromosome[_-]?x|human[_-]?x|hg19[_-]?x)",f.get("filename",""),re.I)]
    (base/"metadata-sra").write_bytes(r.content);(base/"metadata-esearch").write_bytes(search.content)
    (base/"p002-run-records.xml").write_bytes(details.content)
    return dict(status="PASS",paper="P002",human_pipeline="nf-core/eager v2.3.4",human_pipeline_commit=COMMIT,
       source_url=ROOT+"main.nf",full_source_sha256=sha(main),source_command_lines=cmd,human_command_excerpt_sha256=sha(snippet.encode()),
       angsd_release_reported="0.935",human_assembly="GRCh37 (hg19)",source_interval="5000000-154900000",minimum_mapping_quality=30,minimum_base_quality=30,
       wrapper_sha256=sha(wrap),reported_by_eager=["Method1 MOM and ML with SE","Method2 MOM and ML with SE"],matched_panel_sha256=sha(panel),
       host_males_reported=4,reported_contamination="0.0 ± 0.0 for all analysed individuals",
       source_reported_estimator_or_informative_sites="Not specified in the article.",
       archive_metadata_url=url,archive_metadata_sha256=sha(r.content),archive_runs=len(items),human_taxonomy_rows=len(human),original_file_records=len(original),explicit_X_file_rows=len(tagged),run_metadata_sha256=sha(details.content),source_metadata="NCBI SRA metadata for the mirrored ENA project; original submitted filenames only",
       replay_status="SKIPPED",reason="The study archive has no separately identified human chromosome-X input. Only catalog metadata were examined. Exact human intermediate counts and ANGSD report files were unavailable.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    r=audit(a.root);assert r["archive_runs"]==26 and r["original_file_records"]==46 and r["human_taxonomy_rows"]==r["explicit_X_file_rows"]==0
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
