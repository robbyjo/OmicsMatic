#!/usr/bin/env python3
"""Lock the original named summary and parser sources; archive only unmodified public files."""
import argparse
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZIP_STORED, ZipFile, ZipInfo


RELEASES = {
    "beast-mcmc": ("d66c95222d0c3ae799b9e042326d58a13df1b856", [
        "LICENSE", "src/dr/stats/DiscreteStatistics.java", "src/dr/stats/FrequencyCounter.java",
        *["src/dr/inference/trace/" + name + ".java" for name in (
            "Trace", "TraceType", "NumberUtils", "TraceDistribution", "TraceCorrelation",
            "AbstractTraceList", "FilteredTraceList", "LogFileTraces")]]),
    "tracer": ("317428c64bd6f59f0dde5456edf5a8824b32f3bc", [
        "src/tracer/traces/CombinedTraces.java", "src/tracer/traces/SummaryStatisticsPanel.java"]),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    sources = [(repo + "/" + path, f"https://raw.githubusercontent.com/beast-dev/{repo}/{sha}/{path}")
               for repo,(sha, paths) in RELEASES.items() for path in paths]

    def fetch(item):
        name, url = item
        with urlopen(url, timeout=60) as stream:
            data = stream.read()
        return name, url, data

    entries = []
    with ThreadPoolExecutor(5) as workers, ZipFile(args.zip,"x",compression=ZIP_STORED) as z:
        for name, url, data in workers.map(fetch, sorted(sources)):
            info = ZipInfo(name, (1980,1,1,0,0,0))
            info.external_attr = 0o100644 << 16
            z.writestr(info, data)
            entries.append({"name":name,"source":url,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest()})
    payload = args.zip.read_bytes()
    checksum = hashlib.sha256(payload).hexdigest()
    uri = "gs://fhs-data/joehanes/omicsmatic/references/tracer/numeric-sources/" + checksum + ".zip"
    describe = ["gcloud","storage","objects","describe",uri,"--format=json"]
    meta = subprocess.run(describe,capture_output=True)
    if meta.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(args.zip),uri],check=True)
        meta = subprocess.run(describe,capture_output=True,check=True)
    meta = json.loads(meta.stdout)
    qualified = uri+"#"+str(meta["generation"])
    fetched = subprocess.check_output(["gcloud","storage","cat",qualified])
    assert fetched == payload and int(meta["size"]) == len(payload)
    args.out.write_text(json.dumps({"status":"PASS","objects":[{"uri":uri,"generation":str(meta["generation"]),
        "bytes":len(payload),"sha256":checksum,"full_generation_readback_verified":True,
        "restore":["gcloud","storage","cp",qualified,"tracer-numeric-sources.zip"]}],
        "source_entries":entries, "source_titles":{"tracer":"Tracer 1.7.2","beast-mcmc":"BEAST 1.10.4 dr.stats and dr.inference.trace"},
        "runtime_basis":"Version-specific numeric checks use the three released Tracer application JARs. The source archive records the inspected definitions.",
        "license":"Original license text and per-file headers are preserved unchanged."}, indent=2)+"\n")


if __name__ == "__main__":
    main()
