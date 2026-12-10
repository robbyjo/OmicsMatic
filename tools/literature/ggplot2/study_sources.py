"""Restore or verify public data for the two ggplot2 figure comparisons."""
import argparse
import hashlib
import json
import subprocess
import urllib.request
import zipfile
from pathlib import Path

SOURCE = "https://raw.githubusercontent.com/mskilab/loose_ends_2023/f68a5d7f539970b80650b0fb160b4ad3e6a17aa6/notebooks/"
WORKBOOK = SOURCE.replace("raw.githubusercontent.com/", "media.githubusercontent.com/media/") + "source_data/"
ASSETS = {
    "retina.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC10719112.1/41586_2023_6638_MOESM8_ESM.xlsx", "9756df63a99bdf81e4923ddae0dcf78bff107ac930f1d73030732496714a1cc5"),
    "figure_1.xlsx": (WORKBOOK + "figure_1.xlsx", "e1b7cc6670fb4985f3ca78f1aedb5862e28669f63d5c8cd1dc16b41ed22c7ab3"),
    "figure_2.xlsx": (WORKBOOK + "figure_2.xlsx", "69a78ab275e3711b249f5c060b79a2e6a3b278eb9c0ce618fe3a49dbc67c5635"),
    "cncp.rds": (SOURCE + "data/benchmarking/cncp.rds", "8b65e7b388523282958c845b2b9d6119a6964cd1dacc58612cf40db74b82a113"),
    "loose-reads.rds": (SOURCE + "data/sequence_context/loose.reads.overall.rds", "f64d80bb16c17a06af3fb0c558c46a7573e81b658bd8e386d8719cfbe5686d4c"),
}
SCRIPTS = {
    "retina.Rmd": ("https://raw.githubusercontent.com/shekharlab/RetinaEvolution/8a9bd8dd225157d813255f8e86160f51424c17ea/Figure%20Scripts/Figure%202.Rmd", "e10504ca0617ef14f5101a7f0bd3a27f49f3578b2bf2e9e5277f9b7109274a3d"),
    "figures.ipynb": (SOURCE + "figures.ipynb", "e855bedb92d84317b93836776ab2663ba3db7e5ab6af549ad8a90426a656560a"),
}
URI = "gs://fhs-data/joehanes/omicsmatic/references/ggplot2/p064-p129-figure-sources-v1/public-figure-data.zip"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def sources(stage, records, fetch):
    result = {}
    for name, (url, digest) in records.items():
        path = stage / name
        if fetch and not path.exists():
            with urllib.request.urlopen(url, timeout=120) as response:
                data = response.read()
            if sha(data) != digest:
                raise ValueError(f"Unexpected download for {name}")
            with path.open("xb") as target:
                target.write(data)
        data = path.read_bytes()
        if sha(data) != digest:
            raise ValueError(f"Source digest mismatch for {name}")
        result[name] = {"url": url, "bytes": len(data), "sha256": digest}
    return result


def archive(stage, members, authors):
    bundle = stage / "public-figure-data.zip"
    with zipfile.ZipFile(bundle, "x") as out:
        for name in sorted(members):
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            out.writestr(info, (stage/name).read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    # Create-only copy also permits reusing an existing identical object after full readback.
    cmd = ["gcloud", "storage"]
    subprocess.run(cmd + ["cp", "--no-clobber", str(bundle), URI], check=True)
    remote = json.loads(subprocess.check_output(cmd + ["objects", "describe", URI, "--format=json"]))
    exact = URI + "#" + str(remote["generation"])
    with subprocess.Popen(cmd + ["cat", exact], stdout=subprocess.PIPE) as proc:
        downloaded = proc.stdout.read()
        if proc.wait() != 0:
            raise RuntimeError("Exact-generation readback failed")
    if downloaded != bundle.read_bytes() or int(remote["size"]) != len(downloaded):
        raise ValueError("Remote source archive and reconstructed bundle differ")
    receipt = {"status": "PASS", "scope": "Unmodified published figure-data workbooks and upstream R data objects",
               "generation": str(remote["generation"]), "object": exact, "bytes": len(downloaded),
               "sha256": sha(downloaded), "crc32c": remote["crc32c_hash"], "complete_exact_generation_readback": True,
               "members": members, "author_scripts_verified_from_original_urls": authors,
               "restore": ["gcloud", "storage", "cp", exact, bundle.name],
               "unpack": ["python3", "-m", "zipfile", "-e", bundle.name, "restored"]}
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(receipt, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    args.stage.mkdir(exist_ok=True)
    members = sources(args.stage, ASSETS, args.fetch)
    authors = sources(args.stage, SCRIPTS, args.fetch)
    if args.archive:
        archive(args.stage, members, authors)


if __name__ == "__main__":
    main()
