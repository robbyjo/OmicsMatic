"""Archive only original public genome and panel resources at immutable GCS generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BASE="https://raw.githubusercontent.com/cclab-brca/NGTAS_pipeline/894b421474a98929c992605f36b441776529ec98/"
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ampliconseq/1.0-hs37d5-ngtas/"
FILES={
    "hs37d5.fa.gz":("https://s3.amazonaws.com/1000genomes/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz","2555eae3e0dda43c50b70741883d6cd28346cc8286c23e0fa37fb3788c5e6e37"),
    "hs37d5.bwa_index.tgz":("https://zenodo.org/api/records/8045374/files/hs37d5.bwa_index.tgz/content","7b6b0b6c734726565ba471e5662308fa25da0b21d553ff9c803760460d7704fa"),
    "NGTAS_377amplicons_0based.bed":(BASE+"NGTAS_377amplicons_0based.bed","3abff192a5e4b0d8de9d1ae6ffd05ae42be5fb04fae26febff1d2751d13c96d0"),
    "NGTAS_377amplicons_no_primers_0based.bed":(BASE+"NGTAS_377amplicons_no_primers_0based.bed","fdfeba88e50f305242bf1ba7891aece7bc988293357c2c6253e528e06188f2e5"),
    "NGTAS_377amplicons_no_primers_0based_b37.intervals":(BASE+"NGTAS_377amplicons_no_primers_0based_b37.intervals","2b7cbc2e52d1e910c7bd1c1c2313a7d6107593396696cf5be403c45e374f12ed")
}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--refs",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    def mirror(item):
        name,(url,sha)=item;f=a.refs/name
        with f.open("rb") as stream:
            if hashlib.file_digest(stream,"sha256").hexdigest()!=sha:raise ValueError("Reference checksum mismatch "+name)
        return mirror_original(f,name,{"name":name,"source":url,"bytes":f.stat().st_size,"sha256":sha},PREFIX)
    with ThreadPoolExecutor(max_workers=2) as exe:obj=list(exe.map(mirror,FILES.items()))
    assert len(obj)==len(FILES) and all(r["full_generation_readback_verified"] for r in obj)
    a.out.write_text(json.dumps({"status":"PASS","objects":obj,"scope":"Original open human GRCh37 decoy sequence, BWA index and released amplicon coordinates. Human cell-line sequencing, alignments and computed outputs reside on the authorized analysis host."},indent=2)+"\n")

if __name__=="__main__":main()
