"""Validate native BAM import, start/stop anchor placement, and endpoint periodicity on observed yeast footprints."""
import argparse
import json
from pathlib import Path
import subprocess
from native_compare import compare_offsets,compare_sites,compare_frames,end_counts,rows,sha


def main(args):
    source=args.source.resolve()
    inp=source/"inputs"
    dest=args.dest.resolve()
    dest.mkdir()
    checks={}
    for name,opts in [("yeast-auto",[]),("yeast-stop",["--start","false"]),
                      ("yeast-periodic",["--length-filter","periodicity"])]:
        result=dest/name
        upstream=source/"direct"/name
        subprocess.run(["java","-Xmx3g","-jar",str(args.jar.resolve()),"ribowaltz","profile","--bams",str(inp/"yeast-bams.tsv"),
                        "--annotation",str(inp/"yeast-annotation.tsv"),*opts,"--out",str(result)],check=True)
        lengths,off_delta=compare_offsets(result/"offsets.tsv",upstream/"offsets.tsv")
        sites=compare_sites(result/"sites.tsv",upstream/"sites.tsv")
        frames,f1=compare_frames(result/"frames.tsv",upstream/"frames.tsv",["sample","length","region","frame"])
        regions,f2=compare_frames(result/"region-frames.tsv",upstream/"region-frames.tsv",["sample","region","frame"])
        # Endpoint tallies always cover the unfiltered imported reads.
        n=end_counts(source/"direct/yeast-auto/reads.tsv.gz",result/"lengths.tsv")
        best=list(rows(result/"best-offsets.tsv"))
        oracle=list(rows(upstream/"best-offset.tsv"))
        assert len(best)==len(oracle)==1
        assert best[0]["extremity"]==oracle[0]["extremity"].replace("'","")
        assert int(best[0]["offset"])==int(oracle[0]["offset(nts)"])
        checks[name]=dict(input_reads=n,lengths=lengths,consensus=best[0],site_rows=sites,frame_rows=frames,region_rows=regions,
                          max_offset_difference=off_delta,max_abs_frame_percentage_difference=max(f1,f2))
    report=dict(status="PASS",jar_sha256=sha(args.jar),bam_sha256=sha(inp/"yeast-bam/SRR014374.bam"),accession="SRR014374",cases=checks)
    with (dest/"comparison.json").open("x") as f:
        json.dump(report,f,indent=2);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ["source","jar","dest"]: p.add_argument(arg,type=Path)
    main(p.parse_args())
