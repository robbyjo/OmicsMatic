"""Record the exact released Stereopy source and packages loaded by an isolated Python."""
import argparse
import hashlib
import importlib.metadata
import json
import platform
from pathlib import Path

import stereo

SDISTS = {"0.12.1": "3585744f0cc786c3a9ec58e47eee6eb647d6523b2ad2201e7064d8ec7bf27f0a",
          "1.1.0": "78bd327fa4c29bf274a6bdcae693ce304a32ab992e7c8d9ada50ea07d5479976",
          "1.5.1": "7975fefdef60aaf16359af231110735be41e0df3d226743a92676c9468ee7356"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    version = importlib.metadata.version("stereopy")
    source = Path(stereo.__file__).resolve().parent
    names = {d.metadata["Name"] for d in importlib.metadata.distributions() if d.metadata.get("Name")}
    packages = {k: importlib.metadata.version(k) for k in sorted(names, key=str.lower)}
    sources = ["io/reader.py", "io/writer.py", "core/st_pipeline.py", "core/stereo_exp_data.py"]
    report = {"stereopy": version, "python": platform.python_version(), "platform": platform.machine(),
              "distribution_page": "https://pypi.org/project/stereopy/" + version + "/",
              "source_archive_sha256": SDISTS[version],
              "source_module_sha256": {s: hashlib.sha256((source / s).read_bytes()).hexdigest() for s in sources},
              "packages": packages}
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
