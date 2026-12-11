"""Read the actual run_pycistarget calls in the two P008 atlas notebooks."""
import argparse
import ast
import hashlib
import json
from pathlib import Path, PurePosixPath
from urllib.parse import quote
from urllib.request import urlopen

REPO = "ventolab/Human-ReproductiveTract-Development-Atlas"
REV = "6bf543f82433b792940b17acbe06b6acccdcf187"
FOLDER = "analyses_for_figures/figures_3_4_Müllerian_Wolffian_regionalisation/TF_inference_scenicplus/"
NOTEBOOKS = {t:"Mullerian"+t+"Differentiation_SCENICPLUS.ipynb" for t in ("Epithelium","Mesenchyme")}


def inspect(tissue, filename, directory=None):
    path = FOLDER + filename
    url = "https://raw.githubusercontent.com/"+REPO+"/"+REV+"/"+quote(path)
    if directory:
        raw = (directory/filename).read_bytes()
    else:
        with urlopen(url, timeout=60) as source:
            raw = source.read()
    doc = json.loads(raw)
    calls, groups = [], []
    for i,cell in enumerate(doc["cells"]):
        code = "".join(cell.get("source",[]))
        if cell["cell_type"] != "code":
            continue
        if "region_sets['Topics'] =" in code and "region_sets['DARs'] =" in code:
            if "binarized_topic_region[key].index.tolist()" not in code or "DARs_dict[key].index.tolist()" not in code:
                raise ValueError("Unrecognized region-set construction in "+filename)
            groups.append(i)
        if "run_pycistarget(region_sets" not in code:
            continue
        node, = [n for n in ast.walk(ast.parse(code)) if isinstance(n,ast.Call)
                 and isinstance(n.func,ast.Name) and n.func.id=="run_pycistarget"]
        if len(node.args)!=1 or not isinstance(node.args[0],ast.Name) or node.args[0].id!="region_sets":
            raise ValueError("Unexpected motif input in "+filename)
        params = {p.arg:ast.literal_eval(p.value) for p in node.keywords}
        for name in ("ctx_db_path","dem_db_path","path_to_motif_annotations"):
            params[name] = PurePosixPath(params[name]).name
        params.pop("save_path",None)
        params.pop("_temp_dir",None)
        calls.append({"cell_index_zero_based":i,"source_sha256":hashlib.sha256(code.encode()).hexdigest(),
                      "embedded_output_count":len(cell.get("outputs",[])),"parameters":params})
    if len(groups)!=1 or len(calls)!=1:
        raise ValueError("Expected unique notebook input construction and analysis cells in "+filename)
    return {"tissue":tissue,"filename":filename,"url":url,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),
            "git_blob_sha1":hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest(),
            "collections":["Topics","DARs"],"sets_cell_index_zero_based":groups[0],**calls[0]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--notebooks",type=Path,help="Existing copies of both released notebooks")
    ap.add_argument("--out",type=Path,required=True)
    args = ap.parse_args()
    cases = [inspect(t,f,args.notebooks) for t,f in NOTEBOOKS.items()]
    result = {"repository":"https://github.com/"+REPO,"revision":REV,"notebooks":cases,
              "scope":"Author calls and settings. Stored results and ranking database bytes are separate evidence."}
    with args.out.open("x",encoding="utf8") as dst:
        dst.write(json.dumps(result,ensure_ascii=False,indent=2)+"\n")
