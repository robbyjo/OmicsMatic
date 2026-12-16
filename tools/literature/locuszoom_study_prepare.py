"""Extract position-sorted public summary ranges and prepare inputs without joining on position alone."""
import argparse
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import zlib

PANELS={
    "R034-Ala": ("R034-range.retrieved",436210,1436210,936210,"rs3121569"),
    "R040-P": ("R040-P.part.gz",21550000,22050000,21745341,"rs12144120"),
    "R040-ALP": ("R040-ALP.part.gz",21550000,22050000,21854505,"rs11464937"),
}


def complete_records(path):
    payload=path.read_bytes()
    if path.suffix==".gz":
        data=bytearray()
        while payload:
            decoder=zlib.decompressobj(31)
            data.extend(decoder.decompress(payload))
            payload=decoder.unused_data
    else:
        data=payload
    end=data.rfind(b"\n")
    return csv.DictReader(io.StringIO(data[:end+1].decode("ascii")),delimiter="\t")


def prepare(sources,out):
    out.mkdir(parents=True,exist_ok=False)
    values={}
    for name,(file,left,right,index,rsid) in PANELS.items():
        src=sources/file
        rows=[]
        last=0
        for r in complete_records(src):
            chrom=r["chromosome"]
            pos=int(r["base_pair_location"])
            if chrom!="1" or pos>right:
                break
            if pos<last:
                raise ValueError("Unexpected source position order")
            last=pos
            if pos>=left:
                rows.append(r)
        else:
            raise ValueError("Public range did not reach right flank")
        lead,= [r for r in rows if int(r["base_pair_location"])==index]
        assert len({r["variant_id"] for r in rows})==len(rows)
        p=out/name
        p.mkdir()
        specs=[("region.tsv",("variant","chromosome","position","p")),("metal.tsv",("MarkerName","P-value")),("markers.tsv",("marker","chromosome","position","rsid"))]
        for i,(filename,header) in enumerate(specs):
            with (p/filename).open("w",encoding="utf-8",newline="") as dest:
                w=csv.writer(dest,delimiter="\t",lineterminator="\n")
                w.writerow(header)
                for r in rows:
                    marker=r["variant_id"]
                    chrom=r["chromosome"]
                    pos=r["base_pair_location"]
                    val=r["p_value"]
                    values_by_file=((marker,chrom,pos,val),(marker,val),(marker,chrom,pos,rsid if r is lead else ""))
                    w.writerow(values_by_file[i])
        minrow=min(rows,key=lambda r:float(r["p_value"]))
        values[name]=dict(source_file=file,source_sha256=sha256(src.read_bytes()).hexdigest(),bounds=[left,right],
                          build="hg19",sites=len(rows),positions=len({r["base_pair_location"] for r in rows}),
                          lead=lead["variant_id"],rsid=rsid,lead_pos=index,lead_p=lead["p_value"],
                          lead_marginal_p=lead.get("p_value_marginal"),lead_neglog10=-math.log10(float(lead["p_value"])),
                          strongest=minrow["variant_id"],minimum_p=minrow["p_value"])
    (out/"panels.json").write_text(json.dumps(values,indent=2)+"\n")
    return values


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    print(json.dumps(prepare(args.sources,args.out),indent=2))
