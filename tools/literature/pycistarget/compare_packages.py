"""Check that the tested original path is unchanged across the native DEM membership correction."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile

PREFIX="org/jlinalg/cli/PyCisTargetDem"


def file_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def profile(path):
    with zipfile.ZipFile(path) as archive:
        files=[i for i in archive.infolist() if not i.is_dir()]
        if len({i.filename for i in files})!=len(files):
            raise ValueError("Duplicate packaged resource")
        entries={}
        for i in files:
            with archive.open(i) as source:
                entries[i.filename]=hashlib.file_digest(source,"sha256").hexdigest()
        return entries


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ("original-case-jar","corrected-jar","out"):
        cli.add_argument("--"+name,type=Path,required=True)
    args=cli.parse_args()
    old=profile(args.original_case_jar)
    new=profile(args.corrected_jar)
    changed={k:{"before":old.get(k),"after":new.get(k)} for k in sorted(set(old)|set(new)) if old.get(k)!=new.get(k)}
    if not changed or any(not (k==PREFIX+".class" or k.startswith(PREFIX+"$") and k.endswith(".class")) for k in changed):
        raise ValueError("Unexpected executable content change: "+str(list(changed)))
    critical=["org/jlinalg/cli/JLinAlgCli.class","org/jlinalg/cli/PyCisTargetCli.class",
              "org/jlinalg/cli/PyCisTargetOriginal.class","org/jlinalg/pycistarget/original.py"]
    record={"status":"PASS","original_case_jar_sha256":file_digest(args.original_case_jar),
            "corrected_jar_sha256":file_digest(args.corrected_jar),"unchanged_entries":len(set(old)&set(new)-set(changed)),
            "changed_entries":changed,"unchanged_original_entry_points":{k:new[k] for k in critical},
            "scope":"Every uncompressed file in both executable JARs was hashed. Changes are confined to native DEM classes."}
    with args.out.open("x",encoding="utf8") as out:
        out.write(json.dumps(record,indent=2)+"\n")
