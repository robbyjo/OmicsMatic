"""Pin original software distributions and tutorial logs. No calculated outputs are uploaded."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.error
import urllib.parse
import urllib.request


PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/tracer/primate-v1/"
OLD = "816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e"
NEW = "5bd82fa6a0dae938934a52b031922a640972b3b0"
RELEASES = {
    "1.7.0": ("v1.7", "08634942c34eaa146f681f85becede0d0240d2c4", "439bf13f35f1ad1cf3c4dc4bd816fab8616424bfc20ba72441a55d91b4e89a84"),
    "1.7.1": ("v1.7.1", "2d04a02093b98591f6c16009b04964af82cfab1a", "200d7ffa1e48994b71245994e299847ac2be72d3d5c37d9048418557e1d8c12e"),
    "1.7.2": ("v1.7.2", "317428c64bd6f59f0dde5456edf5a8824b32f3bc", "b263e803377a9ae7b377e6637a6734907fb9908265c5451c628286fa87a6d5e2"),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ["sources", "existing_refs", "output"]:
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    sources = []
    for version, (tag, commit, sha) in RELEASES.items():
        name = f"Tracer_v{version}.tgz"
        sources.append(dict(name=name, sha256=sha, source_commit=commit, uri=PREFIX + name,
            license="Original Tracer binary distribution with bundled notices; Tracer source LGPL-2.0-or-later.",
            source_url=f"https://github.com/beast-dev/tracer/releases/download/{tag}/{name}"))
    for name, commit, original, sha in [
        ("historical_primate-mtDNA_long.log", OLD, "primate-mtDNA_long.log", "fd4cc485e5d6e410b18dc63f258242e67375010274e6ccd905739667b3f41279"),
        ("updated_primate-mtDNA.log", NEW, "primate-mtDNA.log", "5f9539ad6f770d2b199d4fc7bb0c20e8940d5a4089e9f3f462f0ce6f5d320e87")]:
        url = f"https://raw.githubusercontent.com/Taming-the-BEAST/Introduction-to-BEAST2/{commit}/precooked_runs/{original}"
        sources.append(dict(name=name, source_commit=commit, uri=PREFIX + name, sha256=sha,
                            source_url=url, license="CC BY 4.0"))
    prior = json.loads(a.existing_refs.read_text())["objects"]
    for old_name, name in [("precooked_runs/primate-mtDNA.log", "historical_primate-mtDNA.log"),
                            ("tutorial-LICENSE", "tutorial-LICENSE")]:
        s, = [s for s in prior if s["name"] == old_name]
        sources.append(dict(s, name=name))

    token = subprocess.check_output(["gcloud", "auth", "print-access-token"], text=True).strip()
    def request(url, data=None):
        headers = {"Authorization": "Bearer " + token, "Content-type": "application/octet-stream"}
        return urllib.request.urlopen(urllib.request.Request(url, data=data, headers=headers), timeout=120)

    def pin(s):
        uri = urllib.parse.urlparse(s["uri"])
        assert uri.scheme == "gs" and uri.netloc == "fhs-data"
        key = uri.path.lstrip("/")
        url = "https://storage.googleapis.com/storage/v1/b/fhs-data/o/" + urllib.parse.quote(key, safe="")
        local = a.sources / s["name"]
        if "generation" not in s:
            assert s["uri"].startswith(PREFIX)
            payload = local.read_bytes()
            assert hashlib.sha256(payload).hexdigest() == s["sha256"]
            try:
                with request(url) as response:
                    meta = json.load(response)
            except urllib.error.HTTPError as e:
                if e.code != 404: raise
                query = urllib.parse.urlencode(dict(name=key, ifGenerationMatch=0, uploadType="media"))
                try:
                    with request("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o?" + query,
                                 payload) as response:
                        meta = json.load(response)
                except urllib.error.HTTPError as concurrent_create:
                    if concurrent_create.code != 412: raise
                    with request(url) as response:
                        meta = json.load(response)
            s.update(generation=meta["generation"], bytes=len(payload))
        with request(url + "?alt=media&generation=" + str(int(s["generation"]))) as response:
            raw = response.read()
        assert len(raw) == s["bytes"] and hashlib.sha256(raw).hexdigest() == s["sha256"]
        if local.exists(): assert raw == local.read_bytes()
        s.update(full_generation_readback_verified=True,
                 restore=["gcloud", "storage", "cp", s["uri"] + "#" + s["generation"], s["name"]])
        return s

    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        objects = list(pool.map(pin, sources))
    data = dict(status="PASS", objects=objects, original_bytes=sum(r["bytes"] for r in objects),
                all_full_generations_verified=True, new_objects=5, existing_objects=2,
                scientific_results_uploaded=False)
    with a.output.open("x") as out:
        out.write(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
