"""Verify and invoke the installed SPRINTER console entry point. No upstream code is bundled."""
import hashlib
import importlib.metadata as metadata
import importlib.util
import json
from pathlib import Path
import platform
import shutil
import sys


COMMIT = "f75e87db86726176ca5ad00d5ed6d55ea3cbeddf"
# Git blob identifiers published by zaccaria-lab/SPRINTER for the v1.0.0 tag.
BLOBS = {
    "__init__.py": "e69de29bb2d1d6434b8b29ae775ad8c2e48c5391",
    "__main__.py": "5a6f84c538c7c4b06e6ab4dc2258467b26801496",
    "bin/sprinter.py": "be95692762e17337c4817fa5732c1867b5847c04",
    "libs/assignrepcells.py": "0387e788f856fcb194a34db1fd3f470fdddbe625",
    "libs/callcn.py": "6aa33113ac220da2dc8194607c9480bd4397d62a",
    "libs/cellinfer.py": "f427d3c60c0b454c8e9ccbf8c48d856f791e8f0e",
    "libs/cncorrect.py": "cd38cc93bdc60479da68fe5ca0ae8d69ac92250a",
    "libs/estrdrs.py": "1d90eb45a57e6e7e3328b4fe6113d37d76c4a811",
    "libs/gccorrect.py": "e832faaab02f0b63430d9e3e2c64e03ee09fff4b",
    "libs/inferG2.py": "a7aee0b17fe2abd57cae05fb12a42be2c2dbbfd1",
    "libs/inferclones.py": "04468ebb8f4a6bb4112046bccfd39e3e427aeac3",
    "libs/logo.py": "a8f9108bb521629821ee4489a6e25481848d6440",
    "libs/preprocess.py": "37c6b4ea4ab3ab99202be27d42697346f6d4745a",
    "libs/repcall.py": "570e451f53992d0f2c249b957df9948c7798d92e",
    "libs/rtcorrect.py": "3c1fb7d0d272834c63f2ea5488168e78da1f2ad1",
    "libs/rtestimate.py": "a41bfb7de6fb452670a0a107870d60ee9c2fb9fd",
    "libs/rtprofile.py": "1003bfeccf2e8480d7d025e6f31d77ba484c1d64",
    "libs/rtsegment.py": "fc3f38b1021705933c9307bd71953e19bbcd9a7b",
    "libs/utils.py": "6e2b6e8f6e5ad52d0d5ad8b1defaa0f9184ddc19",
    "resources/gaps_hg19.tsv": "861e18d7ba36bfccd466c0e5ac0308d4be17b0cd",
    "resources/gccont.csv.gz": "dba52db18f1ebc6a78132a669c297d1efad3e8c7",
    "resources/rtscores.csv.gz": "8f251899cfa19390718613395690363b14f99eb6",
}
DEPENDENCIES = (
    "numpy", "pandas", "scipy", "statsmodels", "hmmlearn", "matplotlib",
    "pybedtools", "scikit-learn", "seaborn", "numba",
)


def verified_entry(arguments):
    dist = metadata.distribution("sprinter")
    if dist.version not in {"1.0", "1.0.0"}:
        raise ValueError(f"Found sprinter {dist.version}. Supply Bioconda sprinter=1.0.0")
    matches = [e for e in dist.entry_points if e.group == "console_scripts" and
               e.name == "sprinter" and e.value == "sprinter.bin.sprinter:main"]
    if len(matches) != 1:
        raise ValueError("The installed distribution lacks the authors' sprinter entry point")
    package = Path(importlib.util.find_spec("sprinter").origin).parent
    for name, expected in BLOBS.items():
        path = package / name
        digest = hashlib.sha1()
        digest.update(f"blob {path.stat().st_size}\0".encode("ascii"))
        with path.open("rb") as source:
            for chunk in iter(lambda: source.read(1048576), b""):
                digest.update(chunk)
        if digest.hexdigest() != expected:
            raise ValueError(f"Installed {name} differs from SPRINTER v1.0.0 ({COMMIT})")
    if "--refgenome" in arguments and not shutil.which("bedtools"):
        raise OSError("Install bedtools in the SPRINTER environment for reference FASTA processing")
    versions = {name: metadata.version(name) for name in DEPENDENCIES}
    main = matches[0].load()
    return main, {"upstream_commit": COMMIT, "upstream_tag": "v1.0.0",
                  "verified_git_blobs": len(BLOBS), "distribution_version": dist.version,
                  "python": platform.python_version(), "interpreter": sys.executable,
                  "dependencies": versions, "entry_point": matches[0].value}


def run():
    profile, prerequisite, *arguments = sys.argv[1:]
    try:
        main, details = verified_entry(arguments)
    except Exception as exc:
        message = f"{type(exc).__name__}: {exc}"
        Path(prerequisite).write_text(message + "\n", encoding="utf-8")
        print(message, file=sys.stderr)
        return 3
    Path(profile).write_text(json.dumps(details, indent=2) + "\n", encoding="utf-8")
    sys.argv = ["sprinter", *arguments]
    return main()


if __name__ == "__main__":
    sys.exit(run())
