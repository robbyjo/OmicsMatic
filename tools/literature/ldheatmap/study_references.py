"""Download the P175 authors' released LD tables and versioned paper PDFs, or restore exact cloud objects."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request, urlopen

COMMIT = "84153d705393aae3dab1ac2c62fe8265717fea89"
API = "https://api.github.com/repos/jlian121/ongoing-selection"
RAW = "https://raw.githubusercontent.com/jlian121/ongoing-selection/" + COMMIT + "/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13504339.1/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/ldheatmap/p175-84153d7/"


def fetch(url):
    request = Request(url, headers={"User-Agent":"OmicsMatic-reproducibility"})
    with urlopen(request, timeout=90) as response:
        return response.read()


def sources():
    tree = json.loads(fetch(API + "/git/trees/" + COMMIT + "?recursive=1"))
    if tree["truncated"]:
        raise ValueError("Incomplete author repository tree")
    files = [dict(name=Path(entry["path"]).name, source=RAW+entry["path"], git_blob=entry["sha"],
                  bytes=entry["size"]) for entry in tree["tree"]
             if entry["path"].startswith("summary_stats/LD_iSAFE/") and entry["path"].endswith(".csv")]
    if len(files) != 11:
        raise ValueError("The frozen study set must have eight square matrices and three anchor tables")
    coord_path = "summary_stats/TWB_LRT_results_all_variants.csv"
    coord, = [entry for entry in tree["tree"] if entry["path"] == coord_path]
    files.append(dict(name=Path(coord_path).name,source=RAW+coord_path,git_blob=coord["sha"],bytes=coord["size"]))
    files.extend([dict(name="article.pdf",source=PMC+"PMC13504339.1.pdf"),
                  dict(name="supplement.pdf",source=PMC+"mmc1.pdf")])
    return files


def check(data, item):
    digest = hashlib.sha256(data).hexdigest()
    if item.get("bytes",len(data)) != len(data) or item.get("sha256",digest) != digest:
        raise ValueError("Study reference length or SHA-256 differs: " + item["name"])
    if "git_blob" in item:
        git_hash = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if git_hash != item["git_blob"]:
            raise ValueError("Source Git object differs: " + item["name"])
    return dict(item, sha256=digest, bytes=len(data))


def retrieve(item, dest, restore, publish):
    name = item["name"]
    if Path(name).name != name:
        raise ValueError("Unexpected reference name")
    local = dest / name
    if restore:
        uri = item["uri"] + "#" + item["generation"]
        data = subprocess.check_output(["gcloud","storage","cat",uri])
    else:
        data = fetch(item["source"])
    record = check(data, item)
    if local.exists():
        check(local.read_bytes(), record)
    else:
        with local.open("xb") as out:
            out.write(data)
    if publish:
        uri = PREFIX + name
        cmd = ["gcloud","storage","objects","describe",uri,"--format=json"]
        response = subprocess.run(cmd,capture_output=True)
        if response.returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(local),uri],check=True,
                           stdout=subprocess.DEVNULL)
        meta = json.loads(subprocess.check_output(cmd))
        generation = str(meta["generation"])
        cloud = subprocess.check_output(["gcloud","storage","cat",uri+"#"+generation])
        check(cloud, record)
        record.update(uri=uri,generation=generation,gcs_crc32c=meta.get("crc32c_hash",meta.get("crc32c")),
                      complete_generation_readback=True)
        if not record["gcs_crc32c"]:
            raise ValueError("Cloud CRC32C unavailable")
    return record


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--restore",type=Path,help="Exact-generation reference inventory")
    mode.add_argument("--publish-inventory",type=Path,help="Create new reference objects and write verified inventory")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    records = json.loads(args.restore.read_bytes())["objects"] if args.restore else sources()
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(lambda row:retrieve(row,args.out,args.restore,args.publish_inventory),records))
    if args.publish_inventory:
        with args.publish_inventory.open("x") as out:
            json.dump(dict(author_commit=COMMIT,pmc_version="PMC13504339.1",objects=results),out,indent=2)
            out.write("\n")
    print("Verified",len(results),"P175 study sources.")
