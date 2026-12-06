"""Record the installed original client, Squidpy source bytes and restoration lock identities."""
import argparse
import hashlib
import importlib.metadata as meta
import json
from pathlib import Path
import platform
import subprocess
from zipfile import ZipFile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wheels",required=True,type=Path)
    p.add_argument("--locks",required=True,type=Path)
    p.add_argument("--deployment-python",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    import sys
    expected={"squidpy":"1.6.1","omnipath":"1.0.12","pandas":"2.2.3","scipy":"1.12.0","numpy":"1.26.4",
              "anndata":"0.10.9","scanpy":"1.10.3","hdf5plugin":"5.0.0"}
    assert platform.python_version()=="3.9.21" and {k:meta.version(k) for k in expected}==expected
    subprocess.run([sys.executable,"-m","pip","check"],check=True)
    wheels={}
    for name,internal in (("omnipath","omnipath/_core/requests/interactions/_utils.py"),("squidpy","squidpy/gr/_ligrec.py")):
        wheel,=args.wheels.glob(name+"-"+expected[name]+"-*.whl")
        with ZipFile(wheel) as archive:
            untouched=archive.read(internal)
        assert meta.distribution(name).locate_file(internal).read_bytes()==untouched
        wheels[name]={"file":wheel.name,"sha256":sha(wheel.read_bytes()),"source_file":internal,
                      "original_source_sha256":sha(untouched),"installed_file_matches_original_wheel":True}
    locks={}
    for name in ("P010-conda-linux-64.txt","P010-pip-linux-64.txt","P010-client-linux-64.txt"):
        content=(args.locks/name).read_bytes()
        n=sum(bool(line.strip()) and not line.startswith(b"@") for line in content.splitlines())
        locks[name]={"packages":n,"sha256":sha(content)}
    script="import importlib.metadata as m,json,platform;print(json.dumps({'python':platform.python_version(),'client':m.version('omnipath'),'pandas':m.version('pandas'),'numpy':m.version('numpy')}))"
    small=json.loads(subprocess.check_output([str(args.deployment_python),"-c",script],text=True))
    assert small["client"]=="1.0.12" and small["pandas"]=="2.2.3" and small["numpy"]=="1.26.4"
    subprocess.run([str(args.deployment_python),"-m","pip","check"],check=True)
    doc={"status":"PASS","platform":platform.system()+" "+platform.machine(),"comparison_python":platform.python_version(),
         "comparison_versions":expected,"package_wheels":wheels,"locks":locks,"pip_check":"PASS",
         "deployment":dict(small,interpreter=str(args.deployment_python)),"upstream_code_licenses":{"squidpy":"BSD-3-Clause","omnipath":"MIT"},
         "run_scope":"Original OmniPath provider assembly and Squidpy preparation of observed pooled gene features."}
    with args.out.open("x",encoding="utf-8") as out:
        json.dump(doc,out,indent=2)
        out.write("\n")


if __name__=="__main__":
    main()
