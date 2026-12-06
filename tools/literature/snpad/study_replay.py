"""Prepare reference inputs and combine private study comparisons into a public aggregate."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess


def reference(refs, out):
    out.mkdir(parents=True, exist_ok=False)
    raw = json.loads((refs / "ucsc-hg19-chr22-map35.json").read_bytes())
    assert raw["genome"] == "hg19" and raw["chrom"] == "chr22"
    start, stop = 35000000, 35200000
    values = raw["wgEncodeDukeMapabilityUniqueness35bp"]
    assert start == raw["start"] and stop == raw["end"] and len(values) == stop-start
    spans = []
    for offset,row in enumerate(values):
        assert row["chrom"] == "chr22" and (row["start"],row["end"])==(start+offset,start+offset+1)
        if row["value"] == 1:
            if spans and spans[-1][1] == row["start"]:
                spans[-1][1] = row["end"]
            else:
                spans.append([row["start"],row["end"]])
    assert len(spans) == 790 and sum(e-s for s,e in spans)==170119
    with (out/"mappable.bed").open("w") as stream:
        for left,right in spans:
            stream.write(f"22\t{left}\t{right}\n")
    with gzip.open(refs/"chr22.fa.gz","rb") as source,(out/"22.fa").open("xb") as dest:
        assert source.readline().strip()==b">chr22"
        dest.write(b">22\n")
        shutil.copyfileobj(source,dest)
    subprocess.run(["samtools","faidx",out/"22.fa"],check=True)


def aggregate(args):
    load=lambda path:json.loads(path.read_bytes())
    rows={p:[load(f) for f in files] for p,files in [("P025",args.p025_region),("P045",[args.p045_region])]}
    assert len(rows["P025"])==2 and sorted(r["source_runs"] for r in rows["P025"])==[4,5]
    for study,results in rows.items():
        for r in results:
            if "distinct_submitted_read_groups" in r:
                r["distinct_merged_read_groups"]=r.pop("distinct_submitted_read_groups")
            assert r["study"]==study and r["caller"]["sites"]==r["caller"]["raw_record_exact"]
            assert all(f["selected_rows_match_bcftools"] and f["native_summary_matches"] for f in r["filters"])
    comparative=load(args.vindija)
    assert all(comparative[k]["entire_native_table_matches"] for k in ("all","masked"))
    evidence={p:load(f) for p,f in [("P025",args.p025_evidence),("P045",args.p045_evidence)]}
    assert evidence["P025"]["workbook_sample_sites"]==86 and evidence["P045"]["workbook_sample_sites"]==84
    printed=load(args.published_calls)
    assert printed["sample_sites"]==62 and printed["publisher_reported"]==59
    assert printed["reported_GT_exact"]+printed["reported_GT_different"]==printed["publisher_reported"]
    producer=sha256(args.jar.read_bytes()).hexdigest()
    result=dict(schema_version=1,status="PASS",jar_sha256=producer,articles_checked=250,
                comparative_vindija=comparative,read_evidence=evidence,regional=rows,p025_printed_genotypes=printed,
                study_fit_scope="Each new model estimated its own 200 kb priors and errors in GRCh37 chromosome 22. These are regional comparisons, not the historical chromosome-wide parameter files.",
                published_allele_evidence_scope="Supplementary counts summarize independently observed bases at the authors' eligible SNVs; they are not the historical diploid snpAD genotypes.",
                current_study_diploid_vcfs_publicly_identified={"P025":False,"P045":False})
    with args.out.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="mode",required=True)
    prep=commands.add_parser("reference")
    prep.add_argument("--refs",type=Path,required=True)
    final=commands.add_parser("aggregate")
    for name in ["jar","vindija","p025-evidence","p045-evidence","p045-region","published-calls"]:
        final.add_argument("--"+name,type=Path,required=True)
    final.add_argument("--p025-region",type=Path,action="append",required=True)
    for sub in [prep,final]: sub.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    if a.mode=="reference": reference(a.refs,a.out)
    else: aggregate(a)
