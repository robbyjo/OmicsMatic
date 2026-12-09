"""Verify or archive the exact public files used for P078 Figure 3b."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/"
COMMIT = "96cba990b29fde5b0e2a8275a05463a34e86e898"
GH = f"https://raw.githubusercontent.com/hringbauer/ancIBD/{COMMIT}/"
PREVIOUS = "gs://fhs-data/joehanes/omicsmatic/references/ancibd/P078-public-inputs-v1"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/ped-sim/P078-figure3b-v1"
# Source, digest, existing generation (where an earlier feature already archived the file).
SOURCES = {
    "41588_2023_1582_MOESM1_ESM.pdf": (PMC + "41588_2023_1582_MOESM1_ESM.pdf", "c2099178eba1002870df19d4e15e21ae0ddd4fb5710ae9de431fa6a3366dac34", "1796444703680248"),
    "41588_2023_1582_MOESM6_ESM.xlsx": (PMC + "41588_2023_1582_MOESM6_ESM.xlsx", "289e60b2b78b909482f06ec1b2c0ec72faea0071b12782c56ca848c7af024f63", "1796444259870277"),
    "PMC10786714.1.pdf": (PMC + "PMC10786714.1.pdf", "e92704ea7d94bb80f1c82c2a7e0800169965a78260768dd1ffcf83aa041bc5a2", None),
    "run_pedsim.ipynb": (GH + "notebook/pedsim/run_pedsim.ipynb", "43f27902c2336f2feb9b98b4b2c5a959b7dbbed6ec464ab816771e3f6df8cb71", None),
    "process_pedsim.ipynb": (GH + "notebook/pedsim/process_pedsim.ipynb", "f1a97fece2b94c90f591b3f39e932ac24d66c719d691818b9d8c20a01aa4f396", None),
    "plot_ibd_scatter.ipynb": (GH + "notebook/figs/plot_ibd_scatter.ipynb", "3cb1cac583df9c6543c2f385ba59ea27fb540c5b85df8133c630e8d5f2112c4e", None),
    "ind_ibd.py": (GH + "package/ancIBD/IO/ind_ibd.py", "799aa29cd3d32691763d65eae6f82bc93d39bf295459a25d696aa2f22b2d29a1", None),
}


P025 = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839475.1/"
SOURCES_025 = {
    "PMC11839475.1.pdf": (P025+"PMC11839475.1.pdf", "424f19560a1b0284255e1eeff63d1659a8fa0d56363daf671e25080b067e555a", None),
    "41586_2024_8420_MOESM1_ESM.pdf": (P025+"41586_2024_8420_MOESM1_ESM.pdf", "613e6e466fd12bb215b51a431697e7d063d3ae1b0e4676902bd57023432a83c7", "1796545223610986"),
    "41586_2024_8420_MOESM4_ESM.xlsx": (P025+"41586_2024_8420_MOESM4_ESM.xlsx", "a7afc4e11d3b728663b0631c4f8d8f12c0bec1b3a68e29222e311db0625931c7", "1796545214777245"),
}


def archive(directory, out, study):
    sources, previous, prefix = SOURCES, PREVIOUS, PREFIX
    if study == "P025":
        sources = SOURCES_025
        previous = "gs://fhs-data/joehanes/omicsmatic/references/kin/published-supplements-v1"
        prefix = "gs://fhs-data/joehanes/omicsmatic/references/ped-sim/P025-figure-v1"
    rows = {}
    for name, (source, expected, generation) in sources.items():
        local = directory / name
        raw = local.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError(f"{name}: input digest mismatch")
        uri = f"{previous if generation else prefix}/{name}"
        if not generation:
            result = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(local), uri],
                                    text=True, capture_output=True)
            if result.returncode and "412" not in result.stderr:
                raise RuntimeError(result.stderr)
        version = uri + "#" + generation if generation else uri
        metadata = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", version, "--format=json"]))
        exact = uri + "#" + str(metadata["generation"])
        payload = subprocess.check_output(["gcloud", "storage", "cat", exact])
        if raw != payload or int(metadata["size"]) != len(raw):
            raise ValueError(f"{name}: exact-generation readback mismatch")
        rows[name] = {"source": source, "bytes": len(raw), "sha256": expected, "generation_uri": exact,
                      "crc32c": metadata.get("crc32c_hash", metadata.get("crc32c")),
                      "full_generation_readback_verified": True, "reused_earlier_generation": bool(generation),
                      "restore": ["gcloud", "storage", "cp", exact, name]}
    with out.open("x", encoding="utf-8") as target:
        json.dump({"status": "PASS", "objects": rows}, target, indent=2)
        target.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("output_json", type=Path)
    parser.add_argument("--study", choices=["P025", "P078"], default="P078")
    args = parser.parse_args()
    archive(args.source_dir, args.output_json, args.study)
