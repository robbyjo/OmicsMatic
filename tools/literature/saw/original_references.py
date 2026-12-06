"""Archive agreed reusable, publisher-checksummed kidney inputs with full GCS-generation readback."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
from original_inputs import BASE, FILES, hashes

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/saw/7.0.1/"
MOUSE = "https://ftp.cngb.org/pub/stomics/STT0000124/supp/reference-data-mouse.tar.gz"
MOUSE_MD5 = "67c79da93b3575b31c7a97fe6e2f17f0"
COMMITS = {"7.0.0": "4650ea1b173818e2abfd8606c37f8c5edabcca16",
           "7.0.1": "d4a00285c787f9ddd558cf2145a53eb7ed99a38e"}


def archive(item):
    path, key, url, expected, algorithm = item
    local = hashes(path)
    if local[algorithm] != expected:
        raise ValueError("Published identity differs: " + key)
    uri = PREFIX + key
    describe = ["gcloud","storage","objects","describe",uri,"--format=json"]
    description = subprocess.run(describe,capture_output=True)
    if description.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True)
        description = subprocess.run(describe,capture_output=True,check=True)
    meta = json.loads(description.stdout)
    generation = str(meta["generation"])
    if not generation.isdecimal() or int(meta["size"]) != local["bytes"]:
        raise ValueError("Invalid GCS generation metadata: " + key)
    pinned = uri + "#" + generation
    digest = hashlib.sha256()
    size = 0
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
        while chunk := proc.stdout.read(4 << 20):
            digest.update(chunk)
            size += len(chunk)
        if proc.wait() or size != local["bytes"] or digest.hexdigest() != local["sha256"]:
            raise ValueError("Generation-specific readback mismatch: " + key)
    return {"key":key,"url":url,**local,"uri":uri,"generation":generation,
            "gcs_crc32c":meta.get("crc32c_hash"),"full_generation_readback_verified":True,
            "restore":["gcloud","storage","cp",pinned,path.name]}


def items(root,group):
    if group == "kidney":
        return [(root/"kidney"/Path(key).name,"kidney/"+Path(key).name,BASE+key,digest,"md5")
                for key,digest in FILES.items()]
    if group == "reference":
        return [(root/"reference-data-mouse.tar.gz","reference/reference-data-mouse.tar.gz",MOUSE,MOUSE_MD5,"md5")]
    source = []
    for version,commit in COMMITS.items():
        sub = root/"7.0.0" if version == "7.0.0" else root
        filename = "Scripts/stereoPipeline_v7.0.sh"
        digest = {"7.0.0":"f1d66228636dcaaf939944f2c29b4404f072682d0eaf0a878f42f8c38506289a",
                  "7.0.1":"2e7efc1b0c87b55b1ffe073a94cb9d2467d876af92fc4db07cebd62c20e70590"}[version]
        source.append((sub/filename,"source/"+version+"/"+filename,
              "https://raw.githubusercontent.com/STOmics/SAW/"+commit+"/"+filename,digest,"sha256"))
    filename = "Test_Data/C02533C1.report.html"
    source.append((root/filename,filename,"https://raw.githubusercontent.com/STOmics/SAW/"+COMMITS["7.0.1"]+"/"+filename,
                   "43e1464e19e0425f76ab72cd36cf84b4ed214e95addef447138791b0f0a28a77","sha256"))
    return source


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs",type=Path,required=True)
    parser.add_argument("--group",choices=["source","reference","kidney"],required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    with ThreadPoolExecutor(3) as pool:
        records = list(pool.map(archive,items(args.refs,args.group)))
    with args.out.open("x") as out:
        json.dump({"status":"PASS","group":args.group,"objects":records},out,indent=2)
        out.write("\n")
