"""Restore the two untreated wild-type P062 expression libraries from GEO."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import subprocess
from pathlib import Path
from urllib.request import urlopen

SERIES = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292137/"
SAMPLES = {"GSM8850985": "WT3m1", "GSM8850986": "WT3m4"}
SUFFIXES = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]


def hashfile(path,alg="sha256"):
    with path.open("rb") as f:return hashlib.file_digest(f,alg).hexdigest()

def acquire(p,url):
    if not p.exists():
        part=p.with_suffix(p.suffix+".partial")
        with urlopen(url,timeout=180) as inp,part.open("xb") as out:
            while chunk:=inp.read(1<<20):out.write(chunk)
        part.rename(p)
    return p

def pin(p,prefix):
    uri=prefix+p.name
    gs=["gcloud","storage"];desc=[*gs,"objects","describe",uri,"--format=value(generation)"]
    check=subprocess.run(desc,capture_output=True)
    if check.returncode:
        subprocess.run([*gs,"cp","--if-generation-match=0",str(p),uri],check=True,capture_output=True)
        check=subprocess.run(desc,capture_output=True,check=True)
    generation=check.stdout.decode().strip();assert generation.isdigit()
    h=hashlib.sha256();size=0
    with subprocess.Popen([*gs,"cat",uri+"#"+generation],stdout=subprocess.PIPE) as proc:
        while chunk:=proc.stdout.read(1<<20):h.update(chunk);size+=len(chunk)
        assert proc.wait()==0
    assert size==p.stat().st_size and h.hexdigest()==hashfile(p)
    return dict(uri=uri,generation=generation,bytes=size,sha256=h.hexdigest(),complete_generation_readback=True,
                restore="gcloud storage cp '"+uri+"#"+generation+"' '"+p.name+"'")

def restore(folder, prefix):
    folder.mkdir(parents=True, exist_ok=True)
    metadata_url = SERIES + "matrix/GSE292137_series_matrix.txt.gz"
    series = urlopen(metadata_url, timeout=60).read()
    rows = list(csv.reader(io.StringIO(gzip.decompress(series).decode()), delimiter="\t"))
    def fields(name):
        return [row[1:] for row in rows if row and row[0] == "!Sample_" + name]
    samples, = fields("geo_accession")
    titles, = fields("title")
    listing = urlopen(SERIES + "suppl/filelist.txt", timeout=60).read()
    sizes = {r[1]:int(r[3]) for r in csv.reader(io.StringIO(listing.decode()), delimiter="\t") if r and r[0]=="File"}
    entries = []
    for accession, label in SAMPLES.items():
        i = samples.index(accession)
        traits = [r[i] for r in fields("characteristics_ch1") if r[i]]
        assert traits == ["tissue: Hippocampus", "genotype: WT"] and "3m_WT" in titles[i]
        for n, suffix in enumerate(SUFFIXES, 1):
            name = accession + "_" + label + "_" + suffix
            urls, = fields("supplementary_file_" + str(n))
            url = urls[i].replace("ftp://", "https://", 1)
            assert url == f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8850nnn/{accession}/suppl/{name}"
            path = acquire(folder/name, url)
            assert path.stat().st_size == sizes[name]
            rec = dict(accession=accession, title=titles[i], characteristics=traits,
                       file=name, source=url, bytes=sizes[name], sha256=hashfile(path))
            if prefix:
                rec.update(pin(path, prefix.rstrip("/") + "/"))
            entries.append(rec)
    return dict(status="PASS", geo="GSE292137", paper="P062", doi="10.1038/s41586-026-10964-z",
                series_matrix_url=metadata_url, series_matrix_sha256=hashlib.sha256(series).hexdigest(),
                file_list_url=SERIES+"suppl/filelist.txt", file_list_sha256=hashlib.sha256(listing).hexdigest(),
                selection="The two three-month wild-type hippocampal libraries without a treatment annotation.",
                files=entries)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--gcs-prefix")
    parser.add_argument("--receipt",type=Path,required=True)
    args=parser.parse_args()
    result=restore(args.directory,args.gcs_prefix)
    with args.receipt.open("x",encoding="utf-8") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
