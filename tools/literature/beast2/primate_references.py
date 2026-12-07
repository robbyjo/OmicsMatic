"""Restore, pin and verify upstream source data for the six-primate BEAST 2.6.0 controls."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import quote
from urllib.request import Request, urlopen

REVISION = "0c8adafd01daf237fd0320f643c6a04c08cfa78b"
SOURCE = "https://raw.githubusercontent.com/CompEvol/beast2/" + REVISION + "/"
BUCKET = "fhs-data"
PREFIX = "joehanes/omicsmatic/references/beast2/primate-regressions-2.6.0/"
FILES = {
    "examples/beast2vs1/testUCRelaxedClockLogNormal.xml": "b1e71ce53cb52c018c7631b025d93fc76736b100e5f800171a085e4e1f729588",
    "examples/beast2vs1/testBSPNoClock.xml": "2e5dc1952f2f0e78bbcf28062b7852db5d1371806696b963d6f4053c71c37e77",
    "src/test/beast/beast2vs1/ClockModelTest.java": "4878ba75515f23acc0a4f62a97f52c41922bb9c246ca26263b7571904ede94f0",
    "src/test/beast/beast2vs1/TreePriorTest.java": "a188578b700ac78119754331badc7a4504ad51d0fa3ab361d7043a9b6337fe52",
    "src/test/beast/beast2vs1/TestFramework.java": "55cc543d4687e950fd8b0af8729cb7cad823eb377271538f6ca29b9e038179c6",
    "src/test/beast/beast2vs1/trace/TraceStatistics.java": "03fff4f2e373e7011322d6611cfa8908c3932d97d172955dec5d2773ea66ff2d",
    "src/test/beast/beast2vs1/trace/Expectation.java": "3a600f2fdaf5a64919ab1704a82e6087b6203d03f24a60377066371bf638f319",
    "src/test/beast/beast2vs1/trace/LogAnalyser.java": "a81e9d1a5e97a126b957439fa98c5373bdcd7a9cb35c271fef63e2640a633f56",
    "src/test/beast/beast2vs1/trace/LogFileTraces.java": "c026a4f8dbae914beeb044d3cb6286542c384c96216e913630eb100296b414d4"
}


def verify(refs):
    refs.mkdir(parents=True, exist_ok=True)
    token = subprocess.check_output(["gcloud", "auth", "print-access-token"], text=True).strip()
    headers = {"Authorization": "Bearer " + token}
    result = []
    for source, checksum in FILES.items():
        path = refs / Path(source).name
        if not path.exists():
            with urlopen(SOURCE + source, timeout=60) as stream:
                data = stream.read()
            if hashlib.sha256(data).hexdigest() != checksum:
                raise ValueError("Upstream checksum differs for " + source)
            with path.open("xb") as out:
                out.write(data)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != checksum:
            raise ValueError("Local checksum differs for " + path.name)
        object_name = PREFIX + path.name
        uri = "gs://" + BUCKET + "/" + object_name
        if subprocess.run(["gcloud", "storage", "ls", uri], capture_output=True).returncode != 0:
            subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", path, uri],
                           check=True, capture_output=True)
        endpoint = "https://storage.googleapis.com/storage/v1/b/" + BUCKET + "/o/" + quote(object_name, safe="")
        with urlopen(Request(endpoint, headers=headers), timeout=60) as response:
            meta = json.load(response)
        generation = meta["generation"]
        with urlopen(Request(endpoint + "?alt=media&generation=" + generation, headers=headers), timeout=60) as response:
            restored = response.read()
        if restored != data or int(meta["size"]) != len(data):
            raise ValueError("Generation readback differs for " + uri)
        result.append(dict(name=path.name, source=SOURCE + source, source_revision=REVISION, sha256=checksum,
                           bytes=len(data), uri=uri, generation=generation, crc32c=meta["crc32c"],
                           full_generation_readback_verified=True, restore=["gcloud", "storage", "cp", uri + "#" + generation, path.name]))
    return {"status":"PASS", "objects":result, "total_bytes":sum(r["bytes"] for r in result)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()
    output = verify(args.refs)
    args.report.write_bytes((json.dumps(output, indent=2) + "\n").encode())
    print(len(output["objects"]), "full generation readbacks", output["total_bytes"], "bytes")
