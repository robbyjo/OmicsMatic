"""Preserve the listed public software and protein references at verified generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


PUBLIC = {
    "ColabFold-v1.5.5.tar.gz": [
        "https://codeload.github.com/sokrypton/ColabFold/tar.gz/675f93a44eee6589a003164b047e7d4183073d1e",
        "12542b0ebe102bd1029819b05296b0f85f1516227e6a294d54dc3d7415536370"
    ],
    "cpython-3.10.18+20250712-x86_64-unknown-linux-gnu-install_only.tar.gz": [
        "https://github.com/astral-sh/python-build-standalone/releases/download/20250712/cpython-3.10.18%2B20250712-x86_64-unknown-linux-gnu-install_only.tar.gz",
        "6153ed29e70fdd9504501b7deee7e95f45810c9eaa681c492fedafc8c8a1f92b"
    ],
    "alphafold_colabfold-2.3.6-py3-none-any.whl": [
        "https://pypi.org/project/alphafold-colabfold/2.3.6/#files",
        "7d4a6cfae3057280c65e21788d659ea6508171f6cb5d0b89076449443513f2e6"
    ],
    "colabfold-1.5.5-py3-none-any.whl": [
        "https://pypi.org/project/colabfold/1.5.5/#files",
        "17fda47baab888c1953f24e0a6458aec23ae0580802f4c649528f837859ce419"
    ],
    "O35516.json": [
        "https://rest.uniprot.org/uniprotkb/O35516.json",
        "42a0ea7360141b0315677b8e34adfb01c5c922fbd9e7b80d8777a36e8c0c6542"
    ],
    "P04114.json": [
        "https://rest.uniprot.org/uniprotkb/P04114.json",
        "9bd63a872aad501efdc54e29bf56bb26299988a6d8a230ab6ddb90b33630d544"
    ],
    "P78504.json": [
        "https://rest.uniprot.org/uniprotkb/P78504.json",
        "4f12c26992bbabae2ddc58d599d38f0888a1d64b1a5ef2ccae681951e3c46b66"
    ],
    "Q04721.json": [
        "https://rest.uniprot.org/uniprotkb/Q04721.json",
        "382f0aef0e60917d0376b789f5ecf40776c2a06f216bd264521f31ea89bf6b47"
    ],
    "Q63722.json": [
        "https://rest.uniprot.org/uniprotkb/Q63722.json",
        "3a41647f3e0946d4849c57de1781cb8ac41ac9957d17e933c6099a82d3ae2255"
    ],
    "Q9QW30.json": [
        "https://rest.uniprot.org/uniprotkb/Q9QW30.json",
        "08013320d5c9a77f5a4c1b3d75aa14a8d626f319b631ce1f84856b5dab704e4f"
    ],
    "Q9QXX0.json": [
        "https://rest.uniprot.org/uniprotkb/Q9QXX0.json",
        "fc76286809fb44fd82987417231db46aaaae70f0fd18042b9cc58ac8651cbdd0"
    ]
}
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/colabfold/1.5.5/"


def signature(stream):
    h = hashlib.sha256()
    size = 0
    for block in iter(lambda: stream.read(8 << 20), b""):
        h.update(block)
        size += len(block)
    return size, h.hexdigest()


def save_reference(path):
    url, expected = PUBLIC[path.name]
    with path.open("rb") as handle:
        size, checksum = signature(handle)
    if checksum != expected:
        raise ValueError(f"Wrong original reference: {path.name}")
    uri = PREFIX + path.name
    inspect = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
    info = subprocess.run(inspect, capture_output=True)
    if info.returncode:
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], check=True)
        info = subprocess.run(inspect, capture_output=True, check=True)
    metadata = json.loads(info.stdout)
    generation = str(metadata["generation"])
    if not generation.isdigit() or int(metadata["size"]) != size:
        raise ValueError("Invalid generation or byte count in object metadata")
    with subprocess.Popen(["gcloud", "storage", "cat", uri + "#" + generation], stdout=subprocess.PIPE) as reader:
        observed = signature(reader.stdout)
        if reader.wait() or observed != (size, expected):
            raise ValueError("Failed complete reference readback: " + path.name)
    return {"name":path.name,"source":url,"bytes":size,"sha256":expected,"uri":uri,"generation":generation,
            "full_generation_readback_verified":True,"restore":["gcloud","storage","cp",uri+"#"+generation,path.name]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with ThreadPoolExecutor(4) as pool:
        records = list(pool.map(save_reference, [args.refs / name for name in PUBLIC]))
    weights = [json.loads((args.weights / ("weights-" + f + ".json")).read_text()) for f in ("ptm", "multimer_v3")]
    if not all(w["full_generation_readback_verified"] and len(w["parameter_files"]) == 5 for w in weights):
        raise ValueError("Incomplete original parameter readback")
    with args.out.open("x") as output:
        json.dump({"status":"PASS","objects":records,"original_parameter_archives":weights},output,indent=2)
        output.write("\n")
