"""Pin the public source material used for the two chromosome figure comparisons."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BASE="gs://fhs-data/joehanes/omicsmatic/references/plotsr/paper-figures-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/"
ZIP=PMC+"PMC13626957.1/41586_2026_10932_MOESM3_ESM.zip"
NCBI="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
FILES={
    "bat-main.pdf": (PMC+"PMC13626957.1/PMC13626957.1.pdf","eba435257741bb9612be42a29535f4d844398ea340ff11129622abf0e87a1cf4"),
    "grape-main.pdf": (PMC+"PMC11631756.1/PMC11631756.1.pdf","75f2feec17d375b3152d5f5d8c549c26ff8bd5ea6221967da2ca322960205893"),
    "grape-supplement.pdf": (PMC+"PMC11631756.1/41588_2024_1967_MOESM1_ESM.pdf","67a17851dab06411d6c53933fe5b32431002a69d1c5772c1a677c3ccf95edf12"),
    "SupplementaryDataTable_1-GenomeStats.xlsx": (ZIP,"a8156f798347b0b18aad12cbc4bf9c7996f073de637d4db79efa4a17267b0502"),
    "SupplementaryDataTable_2-GenomeAccessions.xlsx": (ZIP,"2a09da88d45a26008fd61587b406201fe0e0aba4e46d6ec7ab1e681d5720cdba"),
    "SupplementaryDataTable_3-StructuralVariation.xlsx": (ZIP,"a61857cd931118a991269841fecf6990e6ad8f60dafad9a38f90a2413733d16d"),
    "JABWUV010000022.1.ncbi.fa": (NCBI+"JABWUV010000022.1","2ae62d96c0d512a00369d02d2cff8d57c3ab6287ede3f0864422aa8f0eb147ea"),
    "CM150199.1.ncbi.fa": (NCBI+"CM150199.1","a7ea9bd9af8d069e47d7b1f9b96f88a708e14692e445fae67714f37e33637a10"),
    "CM150153.1.fa": ("https://www.ebi.ac.uk/ena/browser/api/fasta/CM150153.1?download=true","0ed113db92287a79bba30e7097f49b1f800b5e11d5bf58bdf66e638ef2b8afde")}
for accession,digest in {
    "GCA_014108235.1":"a8f399ba999caa1031624173cc738c47f5fa587cc833c9906e93ed40c2fbd2ed",
    "GCA_028538775.1":"e2ea86547ddf67917f528d58ec0ad9bac21e26bc8af0e13f778ede636f92e7ec",
    "GCA_056320955.1":"f4e9576274361653d2712fc97ef81e1f6fd5514f6235aaabc396f60ea02c263b",
    "GCA_056320785.1":"271630c7043341fd8f5c6301bb23f4634ed2c8c1defa19f0862075eb18e79ec7"}.items():
    FILES[accession+".sequence.json"]=("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"+accession+"/sequence_reports?page_size=1000",digest)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path);p.add_argument("old_grape_receipt",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args()
    def check(name):
        src,expected=FILES[name]
        path=a.directory/name
        assert hashlib.sha256(path.read_bytes()).hexdigest()==expected
        row={"name":name,"source":src,"bytes":path.stat().st_size,"sha256":expected}
        if name.endswith(".xlsx"):
            row["zip_member"]="Supplementary Tables/"+name
        if name.endswith(".sequence.json"):
            row["representation"]="Parsed NCBI JSON serialized with two-space indentation and a terminal newline."
        return mirror_original(path,name,row,BASE)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(check,FILES))
    old=json.loads(a.old_grape_receipt.read_text())
    reused=[]
    for name in ("WGT2T_hap1.fa.gz","WGT2T_hap2.fa.gz","grape-ref.fa.gz","grape-query.fa.gz"):
        r=old[name]
        h=hashlib.sha256()
        with (a.directory/name).open("rb") as stream:
            for part in iter(lambda:stream.read(4194304),b""):h.update(part)
        assert h.hexdigest()==r["sha256"] and (a.directory/name).stat().st_size==r["bytes"]
        reused.append(dict(name=name,**r))
    a.out.write_text(json.dumps({"status":"PASS","new_objects":rows,"restored_existing_grape_references":reused},
                                indent=2)+"\n")


if __name__=="__main__":
    main()
