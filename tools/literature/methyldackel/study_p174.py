"""Check the original published P174 group-level DMR table, workflow arguments and public availability."""
import argparse,csv,hashlib,json,re,statistics,sys,urllib.request
from pathlib import Path
import xml.etree.ElementTree as ET

def readback(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def run(root,prior,parser):
    sys.path.insert(0,str(parser));from study_results import read
    book=prior/"mmc2.xlsx";wf=next((prior/"published").rglob("Snakefile"));lock=next((prior/"published").rglob("nf.yaml"))
    assert readback(book)=="97ef32db7a98d80c9da5ebe045743e20f2ec3eeb73b330fe032d9cc5ec927e5b"
    assert readback(wf)=="af0fb2edc4de7f33857ad9848a15469fd993b112e5a5d465b281dc7e2e89458f"
    rows=read(book);table=list(csv.reader((root/"refs/S8.tsv").open(),delimiter="\t"))[1:]
    assert len(rows)==len(table)==598
    for raw,deposited in zip(rows,table):
        assert raw[0]==deposited[0] and list(map(float,raw[1:]))==list(map(float,deposited[1:]))
    txt=wf.read_text();extract=txt.split("rule methyldackel:")[1].split("rule TargetCov:")[0]
    assert "threads:4" in extract and "MethylDackel extract   -o ../04_MethylDackel/{wildcards.sample}/{wildcards.sample} {genome} {input.mkdupbam}" in extract
    assert "MethylDackel mbias {genome} {input.mkdupbam} ../04_MethylDackel/{wildcards.sample}/{wildcards.sample}  --txt" in extract
    assert "REMOVE_DUPLICATES=false" in txt and "methyldackel=0.5.2=h047f149_1" in lock.read_text()
    methods={"sra":"SRA","gds":"GEO DataSets","bioproject":"BioProject"};access={}
    for db,name in methods.items():
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=pubmed&db="+db+"&id=41468891&retmode=xml"
        with urllib.request.urlopen(url,timeout=40) as response:tree=ET.fromstring(response.read())
        assert tree.findtext(".//LinkSet/IdList/Id")=="41468891" and tree.find(".//ERROR") is None
        access[name]=dict(source=url,linked_records=len(tree.findall(".//LinkSetDb/Link/Id")))
    effects=[r[4] for r in rows];counts=[r[5] for r in rows];med=statistics.median
    result=dict(status="PASS",source_rows=len(rows),regions_with_unique_keys=len(set(r[:3] for r in rows)),q_below_0_01=sum(r[3]<.01 for r in rows),
        greater_than_10_percentage_points=sum(abs(r[4])>10 for r in rows),at_least_ten_reported_CpGs=sum(r[5]>=10 for r in rows),reported_cpg_sites=sum(counts),
        case_higher=sum(x>0 for x in effects),case_lower=sum(x<0 for x in effects),median_signed_percentage_point_difference=med(effects),
        median_absolute_percentage_point_difference=med(map(abs,effects)),median_CpGs=med(counts),median_stop_minus_start=med([r[2]-r[1] for r in rows]),
        max_case_minus_control_vs_printed_difference=max(abs((r[-2]-r[-1])-r[4]) for r in rows),matched_public_aggregate_table=True,
        discovery_regions_reported_in_text=817,discovery_regions_absent_from_selected_release=817-len(rows),discovery_cases_reported=13,Figure6_pLoF_missense_control_counts=[4,9,16],
        source_workflow=dict(commit="bf4280b304215de76843e9d646c92d1e1fa6d106",snakefile_sha256=readback(wf),nf_yaml_sha256=readback(lock),pinned="methyldackel=0.5.2=h047f149_1",
            picard="MarkDuplicates REMOVE_DUPLICATES=false",extract="MethylDackel extract -o PREFIX GENOME MARKED_BAM",mbias="MethylDackel mbias GENOME MARKED_BAM PREFIX --txt",
            snakemake_declared_threads=4,caller_thread_option_supplied=False,mergeContext_supplied=False,minDepth_supplied=False,bed_supplied=False),
        linked_archive_records=access,source_workbook_sha256=readback(book),
        limitations="The paper gives a >30x bedGraph filter but no subject-level calls, BAMs, coverage track, mbias table, heatmap matrix or formula for its regional mean. The cited Snakefile stops after extracting calls and reporting coverage. S8 contains group means, effects and test statistics for the 598 selected regions.")
    (root/"STUDY-P174.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("prior",type=Path);p.add_argument("--parser-path",type=Path,default=Path(__file__).resolve().parents[1]/"bwa-meth")
    a=p.parse_args();run(a.root,a.prior,a.parser_path)
