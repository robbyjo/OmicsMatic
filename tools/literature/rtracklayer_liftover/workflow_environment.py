"""Record an installable Linux lock and verify the workflow's original annotation packages in GCS."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

DATA = ("genomeinfodbdata-1.2.11","org.hs.eg.db-3.18.0","go.db-3.18.0",
        "txdb.hsapiens.ucsc.hg19.knowngene-3.2.2","homo.sapiens-1.3.1")


def file_hash(path, algorithm):
    with path.open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()


def resolve_source(item, out):
    mirrors = {"BIOCONDUCTOR": "https://bioconductor.org",
               "GALAXY_BIOARCHIVE": "https://bioarchive.galaxyproject.org",
               "GALAXY_DEPOT": "https://depot.galaxyproject.org"}
    urls = []
    for entry in item["urls"]:
        mirror, resource = entry.split("/", 1)
        urls.append(mirrors[mirror] + "/" + resource)
    first_path = item["urls"][0].split("/", 1)[1]
    urls.extend(host + "/" + first_path for host in
                ("https://bioconductor.statistik.tu-dortmund.de", "https://bioconductor.posit.co"))
    archive = out / item["fn"]
    part = out / (item["fn"] + ".part")
    failures = []
    for url in dict.fromkeys(urls):
        try:
            # The original Bioconda post-link installer uses curl for these public files.
            result = subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error",
                                     "--connect-timeout", "20", "--max-time", "300", "--retry", "1",
                                     "--output", str(part), url], capture_output=True, text=True)
            if result.returncode:
                failures.append(dict(url=url, error=result.stderr.strip()[-500:]))
                continue
            md5 = file_hash(part, "md5")
            if md5 != item["md5"]:
                failures.append(dict(url=url, observed_md5=md5))
                continue
            part.rename(archive)
            return archive, url, md5, failures
        finally:
            part.unlink(missing_ok=True)
    raise ValueError("Could not recover the registry-matched source for " + item["fn"] + ": " + str(failures))


def run(prefix, out, bucket):
    out.mkdir()
    packages=sorted((json.loads(p.read_text()) for p in (prefix/"conda-meta").glob("*.json")),key=lambda p:p["name"])
    lines=["@EXPLICIT"]
    for p in packages:
        if not re.fullmatch(r"https://conda\.anaconda\.org/(?:conda-forge|bioconda)/(?:noarch|linux-64)/[-.+_A-Za-z0-9]+",p["url"]):
            raise ValueError("Unexpected channel or package in the public binary lock")
        if not re.fullmatch(r"[a-f0-9]{32}",p["md5"]):
            raise ValueError("Missing package checksum: "+p["name"])
        lines.append(p["url"]+"#"+p["md5"])
    lock=out/"workflow-linux64.lock"
    lock.write_text("\n".join(lines)+"\n")
    registry=json.loads((prefix/"share/bioconductor-data-packages/dataURLs.json").read_text())
    refs=[]
    for key in DATA:
        item=registry[key]
        checked,url,md5,unavailable=resolve_source(item,out)
        name=item["fn"]
        sha=file_hash(checked,"sha256")
        obj=bucket.rstrip("/")+"/"+name
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(checked),obj],capture_output=True)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",obj,"--format=json"]))
        gen=str(meta["generation"])
        with subprocess.Popen(["gcloud","storage","cat",obj+"#"+gen],stdout=subprocess.PIPE) as read:
            remote_hash=hashlib.file_digest(read.stdout,"sha256").hexdigest()
            read.stdout.close()
            if read.wait() or remote_hash!=sha or checked.stat().st_size!=int(meta["size"]):
                raise ValueError("Immutable generation readback differs: "+name)
        refs.append(dict(file=name,source=url,uri=obj,generation=gen,bytes=checked.stat().st_size,sha256=sha,
                         source_md5=md5,registry_md5=item["md5"],source_kind="original_annotation_source",
                         unavailable_mirrors=unavailable,crc32c=meta.get("crc32c_hash",meta.get("crc32c")),complete_readback=True,
                         restore='gcloud storage cp "'+obj+'#'+gen+'" "'+name+'"'))
    versions=subprocess.check_output([str(prefix/"bin/Rscript"),"--vanilla","-e",
        'for(p in c("liftOver","gwascat","rtracklayer","GenomicRanges","GenomeInfoDb","Homo.sapiens")) cat(p,as.character(packageVersion(p)),"\\n")'],text=True)
    result=dict(status="PASS",platform="linux-64",r_versions=dict(x.split() for x in versions.splitlines()),
                registry_sha256=file_hash(prefix/"share/bioconductor-data-packages/dataURLs.json","sha256"),
                explicit_conda_packages=len(packages),explicit_lock_md5_per_archive=True,
                lock_sha256=file_hash(lock,"sha256"),reference_packages=refs)
    (out/"WORKFLOW-ENVIRONMENT.json").write_text(json.dumps(result,indent=2)+"\n")
    print(len(packages),"binary packages and",len(refs),"verified annotation inputs")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bucket",required=True)
    a=p.parse_args()
    run(a.prefix.resolve(),a.out.resolve(),a.bucket)
