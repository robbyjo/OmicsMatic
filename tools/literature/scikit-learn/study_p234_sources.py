"""Fetch and verify the three open, versioned P234 study source archives."""
import argparse
import base64
import concurrent.futures
import hashlib
import io
import json
import os
import tarfile
import tempfile
import urllib.parse
from pathlib import Path
import subprocess
import urllib.request

RECORD = "https://zenodo.org/api/records/18320563"
FILES = {"clusters.tar.gz": (423366, "ba45279c3097e03e5c08a08f56e6c357"),
         "expression_inputs.tar.gz": (71565576, "51f2594e3d252b3612f83fca278efbd6"),
         "pc_inputs.tar.gz": (71504977, "466b731c53518870f7376776824e156a")}


def hashes(stream, output=None):
    md5, sha256, total = hashlib.md5(), hashlib.sha256(), 0
    while block := stream.read(1024 * 1024):
        total += len(block)
        md5.update(block)
        sha256.update(block)
        if output is not None:
            output.write(block)
    return total, md5.hexdigest(), sha256.hexdigest()


def retrieve(folder, file):
    name = file["key"]
    expected_size, expected_md5 = FILES[name]
    assert (file["size"], file["checksum"]) == (expected_size, "md5:" + expected_md5)
    url = file["links"]["self"]
    dest = folder / name
    if dest.exists():
        with dest.open("rb") as stream:
            size, md5, sha = hashes(stream)
    else:
        request = urllib.request.Request(url, headers={"User-Agent": "OmicsMatic P234 source verification"})
        temp = tempfile.NamedTemporaryFile(dir=folder, prefix=name+".", suffix=".part", delete=False)
        part = Path(temp.name)
        try:
            with temp, urllib.request.urlopen(request, timeout=180) as stream:
                size, md5, sha = hashes(stream, temp)
            assert (size, md5) == (expected_size, expected_md5)
            try:
                os.link(part, dest)
            except FileExistsError:
                with dest.open("rb") as existing:
                    assert hashes(existing) == (size, md5, sha)
        finally:
            part.unlink(missing_ok=True)
    assert (size, md5) == (expected_size, expected_md5)
    return {"filename": name, "source_url": url, "bytes": size, "md5": md5, "sha256": sha}


def backup(folder, record, prefix):
    remote = prefix.rstrip("/") + "/" + record["filename"]
    def describe():
        return subprocess.run(["gcloud", "storage", "objects", "describe", remote, "--format=json"],
                              text=True, capture_output=True)
    check = describe()
    if check.returncode:
        copy = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(folder/record["filename"]), remote],
                              text=True, capture_output=True)
        check = describe()
        if check.returncode:
            raise RuntimeError("Could not create or recover the expected reference object. " + copy.stderr + check.stderr)
    meta = json.loads(check.stdout)
    generation = str(meta["generation"])
    assert generation.isdigit() and int(meta["size"]) == record["bytes"]
    with subprocess.Popen(["gcloud", "storage", "cat", remote + "#" + generation], stdout=subprocess.PIPE) as child:
        digest = hashes(child.stdout)
        assert child.wait() == 0
    assert digest == (record["bytes"], record["md5"], record["sha256"])
    return {"object": remote, "generation": generation, "verified": "full-generation-readback",
            "bytes": record["bytes"], "sha256": record["sha256"], "md5": record["md5"]}


def gtex_covariates(folder):
    key = "bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_covariates.tar.gz"
    generation = "1675875494556271"
    url = "https://storage.googleapis.com/storage/v1/b/adult-gtex/o/" + urllib.parse.quote(key, safe="")
    with urllib.request.urlopen(url + "?generation=" + generation, timeout=30) as reader:
        meta = json.load(reader)
    assert meta["generation"] == generation and int(meta["size"]) == 6561321
    with urllib.request.urlopen(meta["mediaLink"], timeout=90) as reader:
        data = reader.read()
    assert len(data) == 6561321
    assert base64.b64encode(hashlib.md5(data).digest()).decode() == meta["md5Hash"] == "96UBf3E1HjIlOl0NTSb/iw=="
    assert hashlib.sha256(data).hexdigest() == "704a0aa10550aeda93dd92e7d36c757b50bd1bd5f0a754445300bb1edfd1fa46"
    member = "GTEx_Analysis_v8_eQTL_covariates/Whole_Blood.v8.covariates.txt"
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        table = archive.extractfile(member).read()
    assert hashlib.sha256(table).hexdigest() == "d645936acec464e0f03a468da3fbcaeef29ffce5aeeac3f66e045971b9da8186"
    path = folder/"Whole_Blood.v8.covariates.txt"
    if path.exists():
        assert path.read_bytes()==table
    else:
        with path.open("xb") as dest:
            dest.write(table)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--with-gtex-covariates",action="store_true",help="Also recover the published whole-blood covariate table by its exact public GCS generation")
    p.add_argument("--gcs-prefix",help="Create-only reference location; existing generations must also pass full readback")
    o = p.parse_args()
    o.directory.mkdir(parents=True,exist_ok=True)
    request=urllib.request.Request(RECORD,headers={"User-Agent":"OmicsMatic P234 source verification"})
    with urllib.request.urlopen(request,timeout=45) as stream:
        catalog=json.load(stream)
    assert str(catalog["id"])=="18320563" and catalog["metadata"]["access_right"]=="open"
    files=[f for f in catalog["files"] if f["key"] in FILES]
    assert len(files)==len(FILES)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        records=list(pool.map(lambda row:retrieve(o.directory,row),files))
    data={"record_doi":"10.5281/zenodo.18320563","license":catalog["metadata"].get("license"),"files":records}
    (o.directory/"source-receipt.json").write_text(json.dumps(data,indent=2)+"\n")
    if o.with_gtex_covariates:
        gtex_covariates(o.directory)
    if o.gcs_prefix:
        if not o.gcs_prefix.startswith("gs://"):
            p.error("--gcs-prefix must be a gs:// bucket and path")
        results=[backup(o.directory,r,o.gcs_prefix) for r in records]
        (o.directory/"reference-recovery.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    main()
