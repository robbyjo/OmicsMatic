"""Map a selected foreground with the original mapper before it opens a partial rank Feather."""
import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd
import pyranges as pr
from pycistarget.utils import target_to_query

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--sets", type=Path, required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--collection", required=True)
    parser.add_argument("--universe", type=Path, required=True)
    parser.add_argument("--materialized", type=Path, required=True)
    parser.add_argument("--without-promoters-tss", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args=parser.parse_args()
    sets=pd.read_csv(args.sets,sep="\t")
    group=sets.loc[(sets["collection"]==args.collection)&(sets["set"]==args.target),["chrom","start","end"]]
    ranges=pr.PyRanges(group.rename(columns={"chrom":"Chromosome","start":"Start","end":"End"}).drop_duplicates())
    if args.without_promoters_tss:
        tss=pd.read_csv(args.without_promoters_tss,sep="\t")
        mask=pr.PyRanges(pd.DataFrame({"Chromosome":tss.chrom,"Start":tss.tss-500,"End":tss.tss+500}).drop_duplicates())
        ranges=ranges.overlap(mask,invert=True)
    bed=pd.read_csv(args.universe,sep="\t",header=None,usecols=[0,1,2],names=["Chromosome","Start","End"])
    mapping=target_to_query(ranges,pr.PyRanges(bed),fraction_overlap=.4)
    requested=set(mapping.Query)
    materialized=set(args.materialized.read_text().splitlines())
    if not requested or not requested<=materialized:
        raise ValueError("Refusing the incomplete ranking Feather. Required original-mapped regions are absent.")
    encoded=("\n".join(sorted(requested))+"\n").encode()
    with args.out.open("xb") as out:
        out.write(encoded)
    print(json.dumps(dict(matched_target_regions=len(set(mapping.Target)),input_queries=len(ranges),
        mapped_pairs=len(mapping),requested_db_regions=len(requested),universe_regions=len(bed),
        verified_requested_regions_sha256=hashlib.sha256(encoded).hexdigest())))
