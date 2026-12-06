"""Check the native state query against the H1 track deposited with Figure 7f."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def compare(jar, track, output, java="java"):
    lo, hi = 20404582, 58108703
    source_hash = "2c973897ca2790494e19c40e7813710ac92ffb5df1e5cd0bbc8516ba61c61fbb"
    if digest(track) != source_hash:
        raise ValueError("Restore input_data/SPIN/H1_SPIN_merge.bed from the published Zenodo archive")
    query = "chr2:20404583-58108703"
    subprocess.run([java,"-jar",str(jar),"washu","states","--genome","hg38","--name","H1_SPIN",
                    "--region",query,"--bed",str(track),"--out",str(output)],check=True)
    expected = []
    with track.open() as stream:
        for chrom,start,end,category in csv.reader(stream,delimiter="\t"):
            start,end = int(start),int(end)
            if chrom=="chr2" and start<hi and end>lo:
                expected.append((start,end,max(start,lo),min(end,hi),category))
    with (output/"states.tsv").open() as stream:
        actual = [(int(r["feature_start"]),int(r["feature_end"]),int(r["overlap_start"]),
                   int(r["overlap_end"]),r["state"]) for r in csv.DictReader(stream,delimiter="\t")]
    assert actual==expected and len(actual)==40
    covered = right = 0
    for _,_,a,b,_ in sorted(expected):
        covered += max(0,b-max(right,a))
        right = max(right,b)
    with (output/"coverage.tsv").open() as stream:
        row, = csv.DictReader(stream,delimiter="\t")
        assert int(row["covered_bp"])==covered and int(row["uncovered_bp"])==hi-lo-covered
    return dict(status="PASS",source="https://doi.org/10.5281/zenodo.17467184",
                archive_member="input_data/SPIN/H1_SPIN_merge.bed",source_bytes=track.stat().st_size,
                source_sha256=source_hash,jar_sha256=digest(jar),region=query,assembly="hg38",
                source_intervals=len(expected),native_intervals=len(actual),ordered_intervals_clips_and_state_names_equal=True,
                covered_bp=covered,uncovered_bp=hi-lo-covered,states_tsv_sha256=digest(output/"states.tsv"),
                coverage_tsv_sha256=digest(output/"coverage.tsv"))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","track","out","receipt"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--java",default="java")
    args=parser.parse_args()
    report=compare(args.jar,args.track,args.out,args.java)
    with args.receipt.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")
