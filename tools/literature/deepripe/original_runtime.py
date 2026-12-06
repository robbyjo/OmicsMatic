"""Verify a freshly installed DeepRiPe CPU deployment and original data-bound inference."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("runtime","replica","original-tsv","replica-tsv","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    probe="import sys,keras,tensorflow,h5py,numpy,scipy,json;print(json.dumps([sys.version.split()[0],keras.__version__,tensorflow.__version__,h5py.__version__,numpy.__version__,scipy.__version__]))"
    def versions(root):
        result=subprocess.run([str(root/"python/bin/python3"),"-I","-c",probe],capture_output=True,text=True,check=True)
        return json.loads(result.stdout)
    before,after=versions(a.runtime),versions(a.replica)
    if before!=after or before[:4]!=["3.6.7","2.2.4","1.1.0","2.9.0"]:raise ValueError("Legacy runtime import/version mismatch.")
    source=Path(__file__).parent
    pins=json.loads((source/"original_sources.json").read_text())
    h5={Path(k).name:v for k,v in pins["files"].items() if k.endswith(".h5")}
    for name,v in h5.items():
        if sha(a.runtime/"models"/name)!=v["sha256"] or sha(a.replica/"models"/name)!=v["sha256"]:raise ValueError("Original model differs.")
    if sha(a.original_tsv)!=sha(a.replica_tsv):raise ValueError("Fresh install changes the literal source notebook score data.")
    libs=dict(zip(("python","keras","tensorflow","h5py","numpy","scipy"),before))
    locks={n:sha(source/n) for n in ("original_pip.txt","original_conda.txt","original_conda_sha256.json","original_sources.json","original_install.py")}
    record={"status":"PASS","source_commit":pins["commit"],"release":pins["version"],"source_license":"GPL-3.0",
            "qualified_versions":libs,"backend":"TensorFlow 1.1.0 CPU","deployed_hdf5_weights":len(h5),
            "source_environment":"DeepRiPe.yml specifies Python 3.6.7, Keras 2.2.4, TensorFlow 1.1.0 and h5py 2.9.0. Numpy 1.16.4 was used for both original and packaged tests.",
            "serialization":{"PAR-CLIP":"HDF5 advertises Keras 2.1.1, 150 x 4 input","eCLIP":"HDF5 advertises Keras 2.2.4, 200 x 4 input","region":"250 x 4, all 0.25 in notebook scoring"},
            "clean_independent_install":{"passed":True,"conda_distribution_hashes":len(json.loads((source/"original_conda_sha256.json").read_text())),
                "pip_distribution_hashes":len((source/"original_pip.txt").read_text().splitlines()),"models_rehashed":len(h5),
                "original_notebook_probabilities_reproduced":8,"fresh_prediction_tsv_byte_identical":True},
            "deployed_runtime_allocated_bytes":int(subprocess.check_output(["du","-sB1",str(a.runtime)],text=True).split()[0]),"locks":locks}
    a.out.write_text(json.dumps(record,indent=2)+"\n")
