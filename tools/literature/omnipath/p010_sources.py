"""Verify the resource query arguments in the analysis notebooks cited by the paper."""
import argparse
import ast
import hashlib
import json
import urllib.request
from pathlib import Path

REVISION = "ca4d6a5a840c2f429c34ee8373d52145c9c1da76"
BASE = "https://raw.githubusercontent.com/immunoliugy/aging_mouse_thymus/"+REVISION+"/"
FILES = {"code/Reproduce_Fig_3.ipynb":"720d0d7c2b4a0320cdb6831d69dcad270c04beb0b2cc4927fe2dd1fffa68bcbe",
         "code/Reproduce_Fig_S5.ipynb":"25ff5085f458873078bebc43c245b98b0f6f9a54e9e2aafc9ffac86350496f36"}


def fetch(path):
    with urllib.request.urlopen(BASE+path,timeout=45) as response:
        return response.read()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    report={"paper_doi":"10.1038/s41586-025-09873-4","atlas_release":"10.5281/zenodo.17525729","analysis_commit":REVISION,"notebooks":[]}
    for name,pin in FILES.items():
        data=fetch(name)
        assert hashlib.sha256(data).hexdigest()==pin
        matches=[]
        for index,cell in enumerate(json.loads(data)["cells"]):
            lines="".join(cell.get("source",[]))
            if cell.get("cell_type")!="code" or "sq.gr.ligrec(" not in lines:
                continue
            for node in ast.walk(ast.parse(lines)):
                if not isinstance(node,ast.Call) or ast.unparse(node.func)!="sq.gr.ligrec":
                    continue
                fields={arg.arg:ast.literal_eval(arg.value) for arg in node.keywords if arg.arg in
                        {"transmitter_params","receiver_params","interactions_params","complex_policy","interactions","use_raw","n_perms","n_jobs","cluster_key","copy"}}
                assert fields=={"n_perms":1000,"cluster_key":"Cell_type","copy":True,"use_raw":False,
                                "transmitter_params":{"categories":"ligand"},"receiver_params":{"categories":"receptor"},"n_jobs":10}
                matches.append({"zero_based_cell":index,"literal_options":fields})
        assert matches
        report["notebooks"].append({"path":name,"url":BASE+name,"sha256":pin,"source_calls":matches})
    env="environment/environment.yml"
    manifest=fetch(env)
    text=manifest.decode()
    versions=("squidpy==1.6.1","python=3.9.21","numpy=1.26.4","scipy=1.12.0","pandas=2.2.3","anndata==0.10.9","scanpy==1.10.3","hdf5plugin==5.0.0")
    assert all(v in text for v in versions)
    report["declared_environment"]={"url":BASE+env,"sha256":hashlib.sha256(manifest).hexdigest(),"matched_assay_dependency_pins":versions,
                                    "omnipath_pin_declared":("omnipath" in text.lower())}
    assert not report["declared_environment"]["omnipath_pin_declared"]
    with args.out.open("x",encoding="utf-8") as sink:
        json.dump(report,sink,indent=2)
        sink.write("\n")


if __name__=="__main__":
    main()
