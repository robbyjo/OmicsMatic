"""Run and compare all typed native PyWGCNA network modes against a prepared 2.2.1 reference."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from check_network import verify


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def qualify(jar, source, reference, output):
    meta = json.loads((reference/"network.json").read_bytes())
    if meta["version"] != "2.2.1" or sha(source) != meta["input_sha256"]:
        raise ValueError("Expression data or original runtime differs from the reference")
    output.mkdir(parents=True, exist_ok=False)
    measurements = []
    for power in (2, 6):
        for network in ("unsigned", "signed", "signed hybrid"):
            prefix = f"p{power}-{network.replace(' ','-')}"
            for tom in ("unsigned", "signed"):
                for denom in ("min", "mean"):
                    name = prefix+"-tom-"+tom+"-"+denom
                    target = output / name
                    cmd = ["java","-Xmx3g","-XX:ActiveProcessorCount=2","-jar",str(jar),"pywgcna","network",
                           "--expression",str(source),"--power",str(power),"--network-type",network,
                           "--tom-type",tom,"--tom-denom",denom,"--out",str(target),"--no-config","--no-log"]
                    with (output/(name+".log")).open("x") as log:
                        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
                    result = verify(target, reference, prefix, tom, denom)
                    if result["adjacency"]["genes"] != meta["shape"][1]:
                        raise ValueError("Reference dimension or gene order changed")
                    measurements.append(dict(power=power, network_type=network, tom_type=tom, tom_denom=denom, **result))
    report = dict(status="PASS", jar_sha256=sha(jar), shape=meta["shape"], reference_input_sha256=sha(source),
                  upstream_version=meta["version"], tolerance=1e-10, cases=measurements)
    with (output/"comparison.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "expression", "reference", "output"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    qualify(args.jar.resolve(strict=True), args.expression.resolve(strict=True),
            args.reference.resolve(strict=True), args.output.resolve())
