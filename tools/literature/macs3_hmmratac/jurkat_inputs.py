"""Restore P023 Jurkat accessions, Bowtie2 2.3.4.1 and a full UCSC hg19 index for the reconstruction."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import zlib
from zipfile import ZipFile

import requests


BLOCK = 8 * 1024 * 1024
INDEX = "https://genome-idx.s3.amazonaws.com/bt/hg19.zip"
INDEX_ETAG = "e7e89b5e73616c020123b57fa7072300-441"
BOWTIE = "https://github.com/BenLangmead/bowtie2/releases/download/v2.3.4.1/bowtie2-2.3.4.1-linux-x86_64.zip"
TRIM = "https://raw.githubusercontent.com/FelixKrueger/TrimGalore/30edc8180b8fab57d04d3226f44f662e7f9d04a2/trim_galore"
RUNS = {"SRR12368304": (737105085, "3ba214293c8ea384f46d28a69d06efa5"),
        "SRR12368305": (733218687, "a21b3a70296ea315bd649bf9d412cd5b")}


def hash_file(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def fetch(folder, name, url, size, algorithm, expected):
    path = folder / name
    if not path.is_file():
        tmp = folder / (name + ".part")
        with tmp.open("w+b") as stream:
            stream.truncate(size)
            def part(start):
                stop = min(size, start + BLOCK) - 1
                for attempt in range(5):
                    try:
                        opts = {"Range": f"bytes={start}-{stop}", "Accept-Encoding": "identity"}
                        with requests.get(url, headers=opts, timeout=(12, 90)) as reply:
                            reply.raise_for_status()
                            if reply.headers.get("Content-Range") != f"bytes {start}-{stop}/{size}":
                                raise ValueError(f"Unexpected range for {name} at {start}")
                            data = reply.content
                        if len(data) != stop - start + 1 or os.pwrite(stream.fileno(), data, start) != len(data):
                            raise OSError("Incomplete block")
                        return hashlib.md5(data).digest()
                    except (requests.RequestException, ValueError, OSError):
                        if attempt == 4:
                            raise
                        time.sleep(attempt + 1)
            with ThreadPoolExecutor(max_workers=6) as children:
                digests = list(children.map(part, range(0, size, BLOCK)))
        if algorithm == "multipart-md5":
            actual = hashlib.md5(b"".join(digests)).hexdigest() + "-" + str(len(digests))
        else:
            actual = hash_file(tmp, algorithm)
        if actual != expected:
            raise ValueError(f"{name}: source checksum mismatch ({actual})")
        tmp.replace(path)
    if path.stat().st_size != size:
        raise ValueError(f"Incomplete existing file {name}")
    if algorithm == "multipart-md5":
        with path.open("rb") as f:
            parts = [hashlib.md5(b).digest() for b in iter(lambda: f.read(BLOCK), b"")]
        actual = hashlib.md5(b"".join(parts)).hexdigest() + "-" + str(len(parts))
    else:
        actual = hash_file(path, algorithm)
    if actual != expected:
        raise ValueError(f"Invalid existing file {name}")
    return {"file": name, "source": url, "bytes": size, algorithm: expected, "sha256": hash_file(path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    root = args.folder.resolve()
    root.mkdir(exist_ok=True)
    lock = []
    for name, (size, md5) in RUNS.items():
        metadata = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=" + name
        reply = requests.get(metadata, timeout=30)
        reply.raise_for_status()
        data = reply.json()["result"][0]["files"]
        if not any(f["name"] == name and f["type"] == "sra" and f["size"] == size and f["md5"] == md5 for f in data):
            raise ValueError(f"NCBI source record changed: {name}")
        lock.append(fetch(root, name+".sra", "https://sra-pub-run-odp.s3.amazonaws.com/sra/"+name+"/"+name, size, "md5", md5))
        print("Verified", name, flush=True)
    lock.append(fetch(root, "hg19.zip", INDEX, 3694405858, "multipart-md5", INDEX_ETAG))
    with ZipFile(root/"hg19.zip") as archive:
        members = sorted(archive.namelist())
        if members != sorted(["hg19."+suffix+".bt2" for suffix in ("1","2","3","4","rev.1","rev.2")] + ["hg19.dict","hg19.manifest.json"]):
            raise ValueError(f"Unexpected hg19 index members: {members}")
        for member in members:
            dest=root/member
            if not dest.exists():
                archive.extract(member,root)
            else:
                crc=0
                with dest.open("rb") as stream:
                    while chunk:=stream.read(BLOCK):
                        crc=zlib.crc32(chunk,crc)
                if dest.stat().st_size!=archive.getinfo(member).file_size or crc!=archive.getinfo(member).CRC:
                    raise ValueError("Existing hg19 index differs: "+member)
    lock.append(fetch(root,"bowtie2.zip",BOWTIE,54640805,"sha256","dbef2d606cf301391a6814a67d15c8b5726a71736ec34389160aceaa33a5ab6c"))
    names = ("bowtie2-align-s","bowtie2-inspect-s","bowtie2")
    with ZipFile(root/"bowtie2.zip") as archive:
        for name in names:
            candidates = [entry for entry in archive.namelist() if entry.split("/")[-1] == name]
            if len(candidates) != 1:
                raise ValueError("Missing or ambiguous Bowtie2 executable: " + name)
            path = root/name
            payload=archive.read(candidates[0])
            if path.exists():
                if path.read_bytes()!=payload:raise ValueError("Existing binary differs: "+name)
            else:
                path.write_bytes(payload)
            path.chmod(0o755)
    trim = requests.get(TRIM,timeout=40);trim.raise_for_status()
    trim_hash = hashlib.sha256(trim.content).hexdigest()
    if trim_hash != "b885a7e13e31d1bbf3a04a5d44803851fa0d9a8e4f7188c3e7109793b8002bd4":
        raise ValueError("Trim Galore original script changed")
    script=root/"trim_galore"
    if script.exists():
        if script.read_bytes()!=trim.content:raise ValueError("Existing Trim Galore differs")
    else:
        script.write_bytes(trim.content)
    (root/"trim_galore").chmod(0o755)
    lock.append({"file":"trim_galore","source":TRIM,"sha256":trim_hash,"bytes":len(trim.content)})
    versions = subprocess.check_output([root/"bowtie2-align-s","--version"],text=True).splitlines()
    if "2.3.4.1" not in versions[0]:
        raise ValueError("Wrong aligner")
    summary = subprocess.check_output([root/"bowtie2-inspect-s","-s",root/"hg19"],text=True)
    (root/"index-dictionary.txt").write_text(summary)
    sequences = [line.split("\t")[1:] for line in summary.splitlines() if line.startswith("Sequence-")]
    if not ["chr1","249250621"] in sequences or not ["chrX","155270560"] in sequences:
        raise ValueError("Incorrect human hg19 reference dictionary")
    published = json.loads((root/"hg19.manifest.json").read_text())
    assert published["assembly"]=="hg19" and published["inputs"][0]["md5"]=="806c02398f5ac5da8ffd6da2d1d5d1a9"
    expected = {}
    for line in (root/"hg19.dict").read_text().splitlines():
        if line.startswith("@SQ\t"):
            fields=dict(part.split(":",1) for part in line.split("\t")[1:])
            expected[fields["SN"]]=int(fields["LN"])
    actual={row[0]:int(row[1]) for row in sequences}
    haplotypes={"chr17_ctg5_hap1","chr4_ctg9_hap1","chr6_apd_hap1","chr6_cox_hap2","chr6_dbb_hap3",
                "chr6_mann_hap4","chr6_mcf_hap5","chr6_qbl_hap6","chr6_ssto_hap7"}
    if len(actual)!=84 or expected.keys()-actual.keys()!=haplotypes or any(expected.get(k)!=v for k,v in actual.items()):
        raise ValueError("The original Bowtie2 hg19 index and its backfilled UCSC dictionary disagree beyond the nine documented alternate haplotypes")
    result = {"status":"PASS","metadata_only_haplotypes":sorted(haplotypes),"upstream_index_provenance":published,"source_files":lock,"index_members":{n:hash_file(root/n) for n in members},
              "dictionary_sha256":hash_file(root/"index-dictionary.txt"),"sequences":len(sequences),
              "total_reference_bp":sum(int(s[1]) for s in sequences),"aligner_version":versions[0]}
    (root/"inputs.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Verified input set", result["sequences"], flush=True)


if __name__ == "__main__":
    main()
