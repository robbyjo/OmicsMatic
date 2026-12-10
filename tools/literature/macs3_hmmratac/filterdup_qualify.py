"""Compare original and native filtering for the paired BAM and fragment table of SRR1822137."""
import argparse
import csv
import json
from pathlib import Path
from jurkat_qualify import describe_fragments, digest, run


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["jar","macs3","references","out"]:
        parser.add_argument("--"+key,type=Path,required=True)
    a=parser.parse_args()
    a.out.mkdir()
    result={}
    for fmt,file in [("BAMPE","yeast_500k_SRR1822137.bam"),("BEDPE","yeast_500k_SRR1822137.bedpe.gz")]:
        source=a.references/file
        for cap in ["auto","1","all"]:
            label=fmt+"-"+cap
            direct=a.out/(label+"-direct")
            native=a.out/(label+"-native")
            direct.mkdir()
            args=["--format",fmt,"--keep-dup",cap,"--gsize","12100000"]
            run([a.macs3,"filterdup","-i",source,*args,"--outdir",direct,"-o","fragments.bedpe"],a.out/(label+"-direct.log"))
            run(["java","-Xmx2g","-jar",a.jar,"macs3","filterdup","--input",source,*args,"--out",native],a.out/(label+"-native.log"))
            original=describe_fragments(direct/"fragments.bedpe")
            compared=describe_fragments(native/"fragments.bedpe")
            with (native/"summary.tsv").open() as f:
                counts=next(csv.DictReader(f,delimiter="\t"))
            if original!=compared or sum(v[0] for v in original.values())!=int(counts["retained_fragments"]):
                raise ValueError("Different fragment data for "+label)
            result[label]=dict(counts=counts,unchanged_within_chromosome=True,source_sha256=digest(source),
                               original_file_sha256=digest(direct/"fragments.bedpe"),
                               native_file_sha256=digest(native/"fragments.bedpe"),chromosomes=original)
            print(label,counts,flush=True)
    output=dict(status="PASS",accession="SRR1822137",jar_sha256=digest(a.jar),cases=result,
                comparison="Every fragment row compared in order within each chromosome. Six independently filtered cases.")
    (a.out/"comparison.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":
    main()
