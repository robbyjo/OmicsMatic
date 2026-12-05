"""Run the packaged Java converter separately and compare every WIG byte with UCSC."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(work, jar):
    originals = json.loads((work / "ORIGINAL-CONTROLS.json").read_text())
    native = work / "native"
    native.mkdir()
    result = {}
    failures = []
    for name,case in originals["cases"].items():
        output = native / (name+".wig")
        flags=[]
        for opt in case["options"]:
            key,sep,value=opt.partition("=")
            flags.append("--"+key[1:].replace("skipChromCheck","skip-chrom-check"))
            if sep:
                flags.append(value)
        cmd=["java","-XX:ActiveProcessorCount=1","-Xmx256m","-jar",str(jar),
             "bigwig-to-wig","--input",case["input"],"--out",str(output),*flags]
        completed = subprocess.run(cmd,cwd=work,capture_output=True,text=True)
        if completed.returncode != 0 or not output.is_file():
            failures.append([name,completed.returncode,completed.stderr[-500:]])
            continue
        digest=sha(output)
        for edition,ref in case["original"].items():
            original=work/"original"/(name+"-"+edition+".wig")
            if sha(original) != ref["sha256"]:
                raise ValueError(f"Original output changed for {name} {edition}")
            if digest != ref["sha256"]:
                original_data=original.read_bytes()
                data=output.read_bytes()
                pos=next((i for i,(a,b) in enumerate(zip(original_data,data)) if a!=b),min(len(data),len(original_data)))
                failures.append([name,edition,pos,repr(original_data[max(pos-15,0):pos+45]),
                                 repr(data[max(pos-15,0):pos+45])])
        result[name]={"bytes":output.stat().st_size,"sha256":digest,"original_editions":list(case["original"])}
    if failures:
        raise ValueError("Original/packaged mismatches: "+json.dumps(failures))
    return {"native_jar_sha256":sha(jar), "distinct_native_commands":len(result),
            "byte_identical_original_comparisons":sum(len(x["original_editions"]) for x in result.values()),
            "complete_heart_reference":"ENCFF648CMZ", "coordinate_value_validation":"INDEPENDENT-SIGNALS.json",
            "original_receipt_sha256":sha(work/"ORIGINAL-CONTROLS.json"),"cases":result}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    a=p.parse_args()
    result=run(a.work.resolve(),a.jar.resolve())
    (a.work/"ORIGINAL-VS-NATIVE.json").write_text(json.dumps(result,indent=2)+"\n")
