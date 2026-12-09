"""Archive the new human-cell display measurements and verify every private member on readback."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

CASES = ("P144-3g","P174-2g","P174-3b","P174-2g-pdf","P174-3b-pdf")
FILES = ["private-ratios.json","STUDY-PIXELS.json"]
FILES += [f"{c}/{n}" for c in CASES for n in ("regions.tsv","channels.tsv","scalar-expected.tsv","java-output/bands.tsv",
                                               "java-output/manifest.yaml","java-output/analysis-status.json")]
BASE = "gs://fhs-data/joehanes/omicsmatic/references/image-studio/study-v1/"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def create(stage, archive):
    report = json.loads((stage/"STUDY-PIXELS.json").read_bytes())
    if report["status"] != "PASS": raise RuntimeError("Complete the numerical verification before archiving")
    files = list(FILES)
    for case in CASES:
        warning = case+"/java-output/WARNINGS.md"
        if (stage/warning).exists(): files.append(warning)
    members = {}
    with ZipFile(archive,"x",compression=ZIP_DEFLATED) as target:
        for name in sorted(files):
            data = (stage/name).read_bytes(); members[name] = [len(data),digest(data)]
            target.writestr(name,data)
        target.writestr("members.json",json.dumps(members,sort_keys=True).encode())
    verify(archive)


def verify(archive):
    with ZipFile(archive) as saved:
        members = json.loads(saved.read("members.json"))
        optional = {case+"/java-output/WARNINGS.md" for case in CASES}
        if not set(FILES) <= set(members) <= set(FILES)|optional:
            raise ValueError("Unexpected private archive inventory")
        names = saved.namelist()
        if len(names)!=len(set(names)) or set(names)!=set(members)|{"members.json"}:
            raise ValueError("Unexpected private ZIP entries")
        for name,(size,expected) in members.items():
            data = saved.read(name)
            if len(data)!=size or digest(data)!=expected: raise ValueError("Study member readback differs")
        return dict(status="PASS",archive_bytes=archive.stat().st_size,archive_sha256=digest(archive.read_bytes()),
                    member_count=len(members),member_bytes=sum(x[0] for x in members.values()),complete_member_readback=True,
                    scope="Published display-derived cell-line measurements, fixed regions, independent scalar oracle, native output and run manifests.",
                    recovery="On the authorized analysis host, verify ~/.local/share/omicsmatic/image-studio/study-v1/measurements.zip and each file listed in its members.json; restore unmodified public figure and workbook files using STUDY-REFERENCES.json.",
                    reference_prefix=BASE)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["create","verify"])
    p.add_argument("archive",type=Path);p.add_argument("--stage",type=Path);a=p.parse_args()
    if a.action=="create":
        if a.stage is None:p.error("create requires --stage")
        create(a.stage,a.archive)
    else:print(json.dumps(verify(a.archive),indent=2))
