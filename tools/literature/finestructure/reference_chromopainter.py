"""Pin the original UCL worked-example inputs and restrict cloud recovery to its population table and genetic map."""

import argparse
import json
from pathlib import Path

from original_build_chromopainter import COMMIT, sha


BASE = f"https://raw.githubusercontent.com/hellenthal-group-UCL/ChromoPainterV2/{COMMIT}/example/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/finestructure/chromopainterv2-example-v1/"
INPUTS = {
    "BrahuiYorubaSimulation.idfile.txt": (29902, "0ce66fe5981f654770c67f35965c07918993bcce81f6025c00ea0ffce5d39648"),
    "BrahuiYorubaSimulation.poplist.txt": (2283, "22c8aed2483f8f2d489753b7a6f5060e797594a5bbf5d0a05f1e1918456804af"),
    "BrahuiYorubaSimulationChrom22.haplotypes": (20034095, "e01022351bddf97aacd8079290f7a6f3bbd0541e21c436edfd46ed250e516e8e"),
    "BrahuiYorubaSimulationChrom22.recomrates": (183908, "1d0060179c948e1e3bb2c5f405d9ccb2863acab86df1eb5b1d9676d4e859c6a4"),
}
MIRROR = {"BrahuiYorubaSimulation.poplist.txt", "BrahuiYorubaSimulationChrom22.recomrates"}


def original_inputs(directory):
    files = {}
    for name, (size, digest) in INPUTS.items():
        path = directory / name
        if path.stat().st_size != size or sha(path) != digest:
            raise ValueError(f"Original worked-example input differs: {name}")
        files[name] = dict(bytes=size, sha256=digest, source_url=BASE + name)
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    files = original_inputs(args.directory)
    metadata = dict(source="Hellenthal Group, University College London", commit=COMMIT,
                    licence=f"https://github.com/hellenthal-group-UCL/ChromoPainterV2/blob/{COMMIT}/LICENCE.txt",
                    private_or_upstream_only={name: data for name, data in files.items() if name not in MIRROR},
                    scope="The original public source remains the recovery location for the individual donor haplotypes and IDs. The authors released this demonstration with simulated recipients and empirical third-party donors. A grant for cloud redistribution spanning all donor datasets was not established.")
    lock = dict(gcs_bundle_prefix=PREFIX, files={name: data for name, data in files.items() if name in MIRROR},
                metadata=metadata)
    with args.out.open("x") as stream:
        stream.write(json.dumps(lock, indent=2) + "\n")


if __name__ == "__main__":
    main()
