"""Archive and restore the precise public mouse ATAC study inputs used in qualification."""
import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/snapatac2/mouse-studies-v1/"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/samples/"
EASY=GEO+"GSM6538nnn/GSM6538357/suppl/GSM6538357_ATAC_"
CEMBA="https://raw.githubusercontent.com/beyondpie/CEMBA_wmb_snATAC/4605d86a83fe45a38e656ba87df85fe99762f358/"
SOURCES={
 "GSM7876880_CEMBA200305_9L_rm_dlt.h5ad.gz":(GEO+"GSM7876nnn/GSM7876880/suppl/GSM7876880_CEMBA200305_9L_rm_dlt.h5ad.gz","346bea380e8d2535e4562e691469e234d25ec5a4a0870aa3b913c9f4ccc026c2"),
 "41586_2023_6824_MOESM3_ESM.zip":("https://pmc-oa-opendata.s3.amazonaws.com/PMC10719105.1/41586_2023_6824_MOESM3_ESM.zip","7a48a838f263e29cfae906bc69e31c9b9e94ed85c37e2707de7fd08e0678fecd"),
 "Raw_data_bag_1_ren_snATACseq_WMB_Raw.tgz":("https://data.nemoarchive.org/publication_release/ren_snATACseq_WMB/Raw_data_bag_1_ren_snATACseq_WMB_Raw.tgz","d06d4c7cfc6a323de9e6e3d50af2385ef8f57053d2342d304415637eae67400c"),
 "gencode.vM25.basic.annotation.gff3.gz":("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.basic.annotation.gff3.gz","e8ed48bef6a44fdf0db7c10a551d4398aa341318d00fbd9efd69530593106846"),
 "mm10.blacklist.bed":(CEMBA+"meta/mm10.blacklist.bed","8cc8a1b3bea1741030e9144785d63dd58acb39f72d71ac47298c0b78328acac9"),
 "GSM6538357_ATAC_cell_annotation.csv.gz":(EASY+"cell_annotation.csv.gz","710117ae059527672cd7c0365d98d4f9c0c91a0c68c2e7e19041466ed3117931"),
 "GSM6538357_ATAC_peak_annotation.csv.gz":(EASY+"peak_annotation.csv.gz","756a8a75ae1c7f8816aa4e3c33df4bca152ecfb8d86bcb8a52d4d22d1d5a8086"),
 "GSM6538357_ATAC_peak_count.txt.gz":(EASY+"peak_count.txt.gz","7ef988b83ae2beeb1967549625fc20e02926031dbee3f8c9c7434cf5be0b6d54")
}


RAW_BWA="https://ngi-igenomes.s3.eu-west-1.amazonaws.com/igenomes/Mus_musculus/UCSC/mm10/Sequence/BWAIndex/"
RAW_SOURCES={
 "CEMBA200305_9L.demultiplexed.fastq.tar":("https://data.nemoarchive.org/biccn/grant/u19_cemba/cemba/epigenome/sncell/ATACseq/mouse/raw/CEMBA200305_9L/CEMBA200305_9L.demultiplexed.fastq.tar","5b79da70c5cc068228a727fa87224de3999fe5c98144a1aef4a33921a6b3cbd0"),
 "gencode.vM16.annotation.gtf.gz":("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M16/gencode.vM16.annotation.gtf.gz","3015be08cc66f66e8f7d111540337cf65962772a089b8a93354b56430129c9cb"),
 "mm10.chrom.sizes.lite":(CEMBA+"meta/mm10.chrom.sizes.lite","e08ce8d40e33e9197cb50cf7a5f116e5f5cf4ddd232a173ef266c9bc5c7f5715"),
}
for ext,digest in {
 "amb":"4a74e4743d9ce6edab07aeebdc491aaa38250b823ae84e2a76a75da1dc408680",
 "ann":"c2727a9fe24c223cb0e4ba29162c43904057b1bb0bb7fea88a5280974a8e5343",
 "bwt":"9404f8548a29454ff20aac524c4af855160caa77cc1c3bc248b606aba01c20ac",
 "pac":"998eb4020bdb556ef7d617be8cd5a9628501a865af66d926796f4764e9ce5f2b",
 "sa":"27d0aca9bf5c178e8a542e69d271c3392c69dab8f777b5c62614d5df7e723861"
}.items():
    name="genome.fa."+ext
    RAW_SOURCES[name]=(RAW_BWA+name,digest)


def mirror(root,name,sources):
    url, expected = sources[name]
    path=root/name
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=expected:
            raise ValueError("Original checksum differs for "+name)
    row={"source":url,"bytes":path.stat().st_size,"sha256":expected}
    return name,mirror_original(path,name,row,PREFIX)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--raw",action="store_true",help="Mirror the independently aligned raw mouse read and genome references")
    a=p.parse_args()
    sources=RAW_SOURCES if a.raw else SOURCES
    with ThreadPoolExecutor(max_workers=2) as pool:
        files=dict(pool.map(lambda name:mirror(a.originals,name,sources),sources))
    a.output.write_text(json.dumps({"files":files},indent=2)+"\n")
