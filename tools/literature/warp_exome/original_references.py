"""Archive only the named upstream public WARP source and reusable benchmark references."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pinned_reference import mirror_original

RELEASES = {"3.0.0":"02febb52a10c859918760a38b15fac6f7ef3eeea", "3.0.4":"6d22b41e75a0486f5d15a183d40e5ba1053de33e"}
GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/"
IGSR = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/data/CEU/NA12878/exome_alignment/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/warp-exome/"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    sources = {}
    for release, rev in RELEASES.items():
        sources["warp-"+release+".tar.gz"] = ("https://codeload.github.com/broadinstitute/warp/tar.gz/"+rev, "source/")
    rows = json.loads((args.root/"work/test-input-admission.json").read_text())
    wanted = {"Homo_sapiens_assembly38.fasta","Homo_sapiens_assembly38.fasta.fai","Homo_sapiens_assembly38.dict",
              "exome_evaluation_regions.v1.interval_list","exome_calling_regions.v1.interval_list"}
    wanted.update("1000g.phase3.100k.b38.vcf.gz.dat."+s for s in ["bed","mu","UD"])
    for row in rows:
        name = Path(row["uri"]).name
        if name in wanted:
            sources["public/"+name] = (row["uri"]+"#"+row["generation"],"broad-hg38/")
    for suffix in ["bed","vcf.gz","vcf.gz.tbi"]:
        name="HG001_GRCh38_1_22_v4.2.1_benchmark."+suffix
        sources["public/"+name] = (GIAB+name, "giab-v4.2.1/")
    name="NA12878.alt_bwamem_GRCh38DH.20150826.CEU.exome.cram.crai"
    sources["public/NA12878.exome.cram.crai"] = (IGSR+name, "igsr-grch38/")
    if len(sources)!=14: raise ValueError("Expected fourteen source objects")
    out=[]
    for key,(uri,directory) in sources.items():
        p=args.root/"refs"/key
        with p.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
        record=dict(source=uri,bytes=p.stat().st_size,sha256=digest,local=key)
        out.append(mirror_original(p,directory+p.name,record,PREFIX))
        print(p.name, out[-1]["generation"], flush=True)
    args.out.write_text(json.dumps(dict(status="PASS",objects=out,
        scope="Original public sources only. The project retains new call products and the extracted CRAM/BAM privately."),indent=2)+"\n")


if __name__=="__main__":
    main()
