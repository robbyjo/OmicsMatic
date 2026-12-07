"""Pin and fully read back public P201 figures, annotation, supplement and shared quantification references."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

BASE = "gs://fhs-data/joehanes/omicsmatic/references/suppa2/P201/"
ARCHIVE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/"
ENSEMBL = "https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/"
GITLAB = "https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/raw/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/Differential_AS/"
BIOC = "https://bioconductor.org/packages/3.24/data/experiment/src/contrib/tximportData_1.42.0.tar.gz"
NEW = {
    "Homo_sapiens.GRCh38.110.gtf.gz": (ENSEMBL+"Homo_sapiens.GRCh38.110.gtf.gz","5d3c363835bda4cf8ba025f728b190f69d454e894514bb3c81123efdb15ef1b9"),
    "PMC11568790.1.pdf": (ARCHIVE+"PMC11568790.1.pdf","6064e54c1fde3c4c02e0f47a9ac5ac5f09d4dc2cc98bb0e7bc31cdf8b6fd7ea3"),
    "mmc1.pdf": (ARCHIVE+"mmc1.pdf","3cac2baefae25f655cbe74cff88439d763b03f9fcd34571658d22f277b1d7aae")
}
SCRIPT_HASHES = {"SUPPA2_prelim_run.sh":"2871e41620470f21b018d726244f75a1a7dc114e9c893ddbe93430fdcd3cf8f2",
                 "DAS_run.R":"17b3dda22adc3292323dcb8c160df61eb70f0031c39a5e0ae0cc47bed2737073",
                 "DAS_analysis_functions.R":"ee5eefda83f429c47a74cfb434bc7e94c5a6110aa5f512a494b3c965d04830f3"}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def readback(row):
    uri=row["uri"]+"#"+str(row["generation"])
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as p:
        check=hashlib.file_digest(p.stdout,"sha256").hexdigest()
        assert p.wait()==0 and check==row["sha256"]
    assert int(meta["size"])==row["bytes"]
    return {**row,"crc32c":meta.get("crc32c_hash",meta.get("crc32c")),"full_generation_readback":True}


def main():
    command=argparse.ArgumentParser(description=__doc__)
    for key in ("root","dexseq_receipt","sample_receipt","out"):
        command.add_argument(key,type=Path)
    a=command.parse_args()
    refs=[]
    for name,(source,sha) in NEW.items():
        f=a.root/name
        assert digest(f)==sha
        uri=BASE+name
        proc=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(f),uri],capture_output=True,text=True)
        if proc.returncode and not any(s in proc.stderr.lower() for s in ("412","conditionnotmet","precondition")):
            raise RuntimeError(proc.stderr)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        generation=str(meta["generation"])
        refs.append(dict(name=name,uri=uri,source=source,generation=generation,bytes=f.stat().st_size,sha256=sha,
                         restore=["gcloud","storage","cp",uri+"#"+generation,name]))
    for row in json.loads(a.dexseq_receipt.read_bytes())["references"]:
        assert digest(a.root/row["name"])==row["sha256"]
        refs.append(row)
    for row in json.loads(a.sample_receipt.read_bytes())["references"]:
        if row["name"].startswith(("ERR188021.","ERR188088.")):
            sample,kind=row["name"].split(".",1)
            assert digest(a.root/"tximportData/inst/extdata/salmon"/sample/kind)==row["sha256"]
            refs.append(row)
    with ThreadPoolExecutor(3) as pool:
        checked=list(pool.map(readback,refs))
    scripts=[]
    for name,sha in SCRIPT_HASHES.items():
        assert digest(a.root/name)==sha
        scripts.append(dict(name=name,source=GITLAB+name,sha256=sha,bytes=(a.root/name).stat().st_size))
    receipt=dict(status="PASS",all_generation_bytes_read_back=True,total_bytes=sum(x["bytes"] for x in checked),
                 references=checked,author_scripts=scripts,
                 paper="Ibeh et al., American Journal of Human Genetics (2024), DOI 10.1016/j.ajhg.2024.09.004, CC BY-NC-ND 4.0. Unaltered article and supplemental PDFs.",
                 independent_samples=dict(archive=BIOC,version="1.42.0",members=["tximportData/DESCRIPTION","tximportData/inst/extdata/samples.txt"],
                     note="Four measured sample members are byte-identical to the separately pinned, generation-verified public GitHub release objects. Bioconductor sample metadata and package DESCRIPTION were also retained privately."))
    a.out.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
