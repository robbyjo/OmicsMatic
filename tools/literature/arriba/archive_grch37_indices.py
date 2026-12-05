"""Archive qualified GRCh37 STAR indices once per distinct versioned component."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shlex
import subprocess

from mirror_references import BUCKET, DESTINATION, mirror
from run_human_validation import sha

PREFIX = DESTINATION + "indices/GRCh37-Ensembl87/STAR-sjdbOverhang100/"
VERSIONS = ("2.5.3a", "2.7.3a")


def archive(work, manifest):
    records = json.loads(manifest.read_bytes())
    if tuple(sorted(records)) != VERSIONS:
        raise ValueError("Expected the two historical qualified human STAR indices")
    groups = {}
    for version in VERSIONS:
        data = records[version]
        root = work / "refs" / ("index-STAR-" + version)
        params = (root / "genomeParameters.txt").read_text().splitlines()
        if set(p.name for p in root.iterdir()) != set(data["components"]) | {"Log.out"} or "sjdbOverhang\t100" not in params:
            raise ValueError("Unexpected reference index or setting: " + version)
        for name, evidence in data["components"].items():
            p = root/name
            if p.is_symlink() or not p.is_file() or p.stat().st_size != evidence["bytes"]:
                raise ValueError("Changed qualified component " + str(p))
            groups.setdefault((name, evidence["sha256"]), []).append((version, p))
    if len(groups) != 19 or sum(len(sources) for sources in groups.values()) != 30:
        raise ValueError("The original versioned file and shared component counts differ")

    def upload(group):
        (name, pinned), sources = group
        for _,path in sources:
            if sha(path) != pinned:
                raise ValueError("Changed qualified component " + str(path))
        versions = [v for v,_ in sources]
        p = sources[0][1]
        parent = PREFIX + ("shared" if len(versions) > 1 else versions[0]) + "/"
        uri = "gs://" + BUCKET + "/" + parent + name
        if p.stat().st_size >= 256*1024**2:
            # A simple composite upload can lack an MD5. The resumable upload preserves
            # it for independent verification of the exact generation in mirror().
            env = dict(os.environ, CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED="False")
            exists = subprocess.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],
                                    capture_output=True,text=True)
            if exists.returncode:
                cp = subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],
                                    capture_output=True,text=True,env=env)
                if cp.returncode and "412" not in cp.stderr:
                    raise RuntimeError("Cannot store " + name + ": " + cp.stderr)
        original = mirror(p.parent,(name,{}),destination=parent)
        if original["sha256"] != pinned or not original["full_generation_readback_verified"]:
            raise ValueError("Incomplete exact-generation verification " + name)
        original["index_versions"] = versions
        print(name, versions, original["bytes"], original["generation"], flush=True)
        return original

    ordered = sorted(groups.items(),key=lambda entry: -entry[1][0][1].stat().st_size)
    with ThreadPoolExecutor(2) as pool:
        stored = list(pool.map(upload, ordered))
    restore = {}
    for v in VERSIONS:
        values = {}
        for obj in stored:
            if v not in obj["index_versions"]:
                continue
            name = obj["relative"]
            dest = Path("index-STAR-"+v)/name
            values[name] = dict(generation=obj["generation"], sha256=obj["sha256"], bytes=obj["bytes"],
                                restore="gcloud storage cp "+shlex.quote(obj["uri"]+"#"+obj["generation"])+" "+shlex.quote(str(dest)))
        if set(values) != set(records[v]["components"]):
            raise ValueError("Incomplete index mapping " + v)
        restore[v] = values
    return dict(scope="Two complete GRCh37 Ensembl 87 STAR indices for the human RNA study controls and P089 alignments.",
                recorded_utc=datetime.now(timezone.utc).isoformat(), index_manifest_sha256=sha(manifest),
                build_notes="UPSTREAM-INDEXES.json", compressed_reference_recovery="UPSTREAM-REFERENCE-GCS.json",
                object_count=len(stored), stored_bytes=sum(r["bytes"] for r in stored),
                logical_bytes_across_both_indices=sum(r["bytes"]*len(r["index_versions"]) for r in stored),
                objects=sorted(stored,key=lambda r:r["uri"]), restore_by_version=restore)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ("work","manifest","out"):
        cli.add_argument("--"+name,type=Path,required=True)
    args=cli.parse_args()
    if args.out.exists():
        cli.error("Choose a new verification receipt path")
    result=archive(args.work,args.manifest)
    with args.out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
