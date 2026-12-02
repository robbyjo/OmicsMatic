"""Exercise a nondefault encoder, positional fit fraction and optimizer against direct software."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


def compare(java, jar, runtime, source, out):
    out.mkdir()
    matrix = out / "input.csv"
    pd.read_csv(source, nrows=2048).to_csv(matrix, index=False)
    def run(name, args):
        with (out / (name + ".log")).open("w") as log:
            subprocess.run(args, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    run("original", [str(runtime / "tools/python.exe"), "-B", str(runtime / "source/fit.py"), matrix.as_posix(),
                     "--impute_data_file", matrix.as_posix(), "--id_name", "ID", "--seed", "23", "--device", "cpu:0",
                     "--epochs", "3", "--depth", "2", "--encoding_ratio", "0.5", "--copymask_amount", "0.8",
                     "--batch_size", "96", "--lr", "0.05", "--momentum", "0.75", "--val_split", "0.7",
                     "--num_torch_threads", "1", "--save_imputed", "--output", (out / "upstream").as_posix(),
                     "--save_model_path", (out / "original.pth").as_posix()])
    cli=[str(java), "-jar", str(jar), "autocomplete", "--input", str(matrix), "--id-column", "ID"]
    run("package", cli + ["--runtime", str(runtime), "--seed", "23", "--epochs", "3", "--depth", "2",
                          "--encoding-ratio", "0.5", "--copy-mask", "0.8", "--batch-size", "96", "--learning-rate", "0.05",
                          "--momentum", "0.75", "--train-fraction", "0.7", "--out", "trained"])
    draw = out / "trained/results/draw-001"
    run("java", cli + ["--model", str(draw / "model.omac"), "--out", "applied"])
    expected = pd.read_csv(out / "upstream_seed23").set_index("ID")
    result = {}
    for key,path,rtol,atol in [("upstream", draw/"imputed.csv",2e-14,1e-14),
                              ("java", out/"applied/imputed.csv",2e-5,3e-6)]:
        x=pd.read_csv(path).set_index("ID")
        assert x.index.equals(expected.index) and set(x.columns)==set(expected.columns)
        ref=expected[x.columns]
        assert np.allclose(x,ref,rtol=rtol,atol=atol)
        result[key+"_max_absolute_error"]=float((x-ref).abs().max().max())
    assert json.loads((draw/"training-loss.json").read_text())==json.loads((out/"original.pth.json").read_text())
    result.update(epochs=3, participants=len(expected), traits=len(expected.columns), depth=2, encoding_ratio=0.5,
                  copy_mask=0.8, batch_size=96, learning_rate=0.05, momentum=0.75, train_fraction=0.7,
                  seed=23, exact_training_losses=True, jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest())
    (out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["java","jar","runtime","source","out"]:p.add_argument("--"+key,type=Path,required=True)
    compare(**{k:v.resolve() for k,v in vars(p.parse_args()).items()})
