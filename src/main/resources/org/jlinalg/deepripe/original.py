"""Original DeepRiPe RBP scores for the finite public human variant panels in release.json."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys


class Unavailable(Exception):
    pass


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def choose(panel, ids_file):
    available = {v["id"]: v for v in panel["variants"]}
    if len(available) != len(panel["variants"]):
        raise ValueError("Duplicate release variant ID.")
    if not ids_file:
        return list(available)
    path = Path(ids_file)
    if not path.is_file():
        raise Unavailable("Supply the original panel selection file with a one-column id header.")
    with path.open(encoding="utf-8-sig") as f:
        rows=list(csv.reader(f,delimiter="\t"))
    if not rows or rows[0] != ["id"] or any(len(r)!=1 or not r[0] for r in rows[1:]):
        raise ValueError("Use a one-column TSV with header id and at least one exact public panel ID.")
    ids=[r[0] for r in rows[1:]]
    if not ids or len(ids)!=len(set(ids)):
        raise ValueError("The selection must contain distinct public source IDs.")
    if any(v not in available for v in ids):
        raise ValueError("A selected ID is absent from the chosen finite released human variant panel.")
    return ids


def encode_pair(item, width):
    s = item["sequence"]
    if len(s)!=width or set(s)-set("ACGT"):
        raise ValueError("Invalid pinned genomic reference window.")
    i=width//2-1
    reference=s[i]
    if reference != item["genome_ref"] or reference not in (item["allele1"],item["allele2"]):
        raise ValueError("The published alleles and pinned forward reference disagree.")
    # Reproduce the notebook's literal second allele in its strand-oriented input.
    comp=str.maketrans("ACGT","TGCA")
    if item["strand"]=="-":
        s=s.translate(comp)[::-1]
        i=width//2
        effective=item["allele2"].translate(comp)
    elif item["strand"]=="+":
        effective=item["allele2"]
    else:
        raise ValueError("Unsupported released strand.")
    if effective not in (item["allele1"],item["allele2"]) or effective==reference:
        raise ValueError("The source notebook would model a no-op or an unobserved genomic allele at this site.")
    return s, s[:i]+item["allele2"]+s[i+1:]


def child(release, panel_name, ids, runtime, out):
    import numpy as np
    import keras
    import tensorflow as tf
    import h5py
    from keras.models import load_model
    if (keras.__version__,tf.__version__,h5py.__version__)!=("2.2.4","1.1.0","2.9.0"):
        raise Unavailable("Restore Keras 2.2.4, CPU TensorFlow 1.1.0 and h5py 2.9.0 for these original models.")
    panel=release["panels"][panel_name]
    by_id={r["id"]:r for r in panel["variants"]}
    variants=[by_id[i] for i in ids]
    header=["id","assembly","chromosome","position","strand","reported_allele1","reported_allele2",
            "genome_ref","model","RBP","ref_score","alt_score","delta"]
    n=0
    with out.open("w",newline="",encoding="utf-8") as f:
        tab=csv.writer(f,delimiter="\t",lineterminator="\n")
        tab.writerow(header)
        for key,channels in panel["models"].items():
            spec=release["models"][key]
            source=runtime/"models"/spec["filename"]
            if not source.is_file() or digest(source)!=spec["sha256"]:
                raise Unavailable("Restore released model "+spec["filename"]+" and recheck its complete SHA256.")
            model=load_model(str(source),compile=False)
            width=spec["width"]
            if tuple(model.input_shape[0][1:])!=(width,4) or tuple(model.input_shape[1][1:])!=(250,4):
                raise ValueError("Unexpected dimensions of original two-input model.")
            seqs=[seq for v in variants for seq in encode_pair(v,width)]
            onehot=np.asarray([[[int(x==b) for b in "ACGT"] for x in seq] for seq in seqs])
            region=np.full((len(seqs),250,4),0.25)
            preds=model.predict([onehot,region])
            if preds.shape!=(len(seqs),spec["outputs"]):
                raise ValueError("Unexpected original prediction shape.")
            for i,v in enumerate(variants):
                for ch in channels:
                    index=ch["column"]
                    first=preds[2*i,index];second=preds[2*i+1,index]
                    if not (0<=first<=1 and 0<=second<=1):
                        raise ValueError("Nonfinite or out-of-range raw RBP model score.")
                    tab.writerow([v["id"],panel["assembly"],v["chrom"],v["pos"],v["strand"],
                                  v["allele1"],v["allele2"],v["genome_ref"],key,ch["rbp"],
                                  format(first,".17g"),format(second,".17g"),format(second-first,".17g")])
                    n+=1
            keras.backend.clear_session()
    expected=len(variants)*sum(len(v) for v in panel["models"].values())
    if expected==0 or n!=expected:raise ValueError("Incomplete set of RBP outputs.")
    return n


def controller(job):
    o=job["options"];release=json.loads(Path(job["release"]).read_text())
    if job["operation"]!="predict-original" or o["panel"] not in release["panels"]:
        raise ValueError("Choose a verified retrospective human variant panel.")
    panel=release["panels"][o["panel"]];ids=choose(panel,o.get("ids"))
    r=Path(o["runtime-dir"]); py=r/"python/bin/python3"
    if not py.is_file():raise Unavailable("Restore the pinned historical DeepRiPe runtime and supply --runtime-dir.")
    # The runtime cannot substitute arbitrary HDF5 files or variant input.
    for name in panel["models"]:
        m=release["models"][name];path=r/"models"/m["filename"]
        if not path.is_file() or digest(path)!=m["sha256"]:
            raise Unavailable("Missing or changed original HDF5 model: "+m["filename"]+". Restore its recorded generation.")
    if o.get("ids"): source_hash=digest(Path(o["ids"]))
    scratch=Path(job["scratch"])
    data=scratch/"selection.json"
    data.write_text(json.dumps(ids))
    product=scratch/"predictions.tsv"
    env=os.environ.copy()
    env.update(KERAS_BACKEND="tensorflow",CUDA_VISIBLE_DEVICES="",PYTHONNOUSERSITE="1",KERAS_HOME=str(scratch/"keras"))
    env.pop("PYTHONHOME",None);env.pop("PYTHONPATH",None)
    cmd=[str(py),"-I",str(Path(__file__).absolute()),"evaluate",job["release"],o["panel"],str(data),str(r),str(product)]
    rc=subprocess.run(cmd,env=env).returncode
    if rc==3:raise Unavailable("Historical Keras/TensorFlow dependencies are missing or incompatible. Restore the pinned runtime and weights.")
    if rc:raise ValueError("Original DeepRiPe inference failed. Check runtime.log for the underlying error.")
    if o.get("ids") and digest(Path(o["ids"]))!=source_hash:raise ValueError("The panel selection changed during computation.")
    dest=Path(job["products"])/"predictions.tsv"
    import shutil
    shutil.copyfile(product,dest)
    return {"version":release["version"],"operation":job["operation"],"panel":o["panel"],"source_commit":release["commit"],
            "selected_variants":len(ids),"models":len(panel["models"]),
            "predictions":len(ids)*sum(len(x) for x in panel["models"].values()),
            "warnings":panel.get("warnings",[]),"products":{dest.name:{"bytes":dest.stat().st_size,"sha256":digest(dest)}}}


if __name__=="__main__":
    if sys.argv[1]=="evaluate":
        try:
            child(json.loads(Path(sys.argv[2]).read_text()),sys.argv[3],json.loads(Path(sys.argv[4]).read_text()),
                  Path(sys.argv[5]),Path(sys.argv[6]))
        except (ImportError,Unavailable) as exc:
            print(str(exc),file=sys.stderr)
            sys.exit(3)
    else:
        job=json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"));stage=Path(job["stage"])
        try:
            result=controller(job);(stage/"original-result.json").write_text(json.dumps(result,indent=2)+"\n")
        except Exception as e:
            print(str(e),file=sys.stderr);(stage/"runtime-error.txt").write_text(str(e)+"\n")
            sys.exit(3 if isinstance(e,Unavailable) else 2)
