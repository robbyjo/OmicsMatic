"""Restore publication-era NicheNet GPL source and separately published numerical tables."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import requests

COMMIT="a174a13532443d5edd41c444450efd99c97cd209"
BASE="https://raw.githubusercontent.com/saeyslab/nichenetr/"+COMMIT+"/"
PUBLICATION="https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-019-0667-5/MediaObjects/41592_2019_667_MOESM"
SOURCE=("R/application_prediction.R","R/evaluate_model_target_prediction.R","R/evaluate_model_ligand_prediction.R","R/supporting_functions.R",
        "R/utils.R","vignettes/ligand_activity_geneset.md","vignettes/model_evaluation.md","vignettes/evaluation_datasets.xlsx","DESCRIPTION")


def collect(root):
    refs=root/"refs";refs.mkdir(exist_ok=True,parents=True)
    files={"historical-"+name.replace("/","_"):BASE+name for name in SOURCE}
    for n in [4,5,7,12,13]:
        files["paper-file-"+str(n)+".xlsx"]=PUBLICATION+str(n)+"_ESM.xlsx"
    def fetch(item):
        name,url=item
        path=refs/name
        if not path.exists():
            response=requests.get(url,timeout=120);response.raise_for_status();path.write_bytes(response.content)
        return dict(name=name,url=url,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        items=list(pool.map(fetch,files.items()))
    (root/"REVIEW-PUBLICATION-SOURCES.json").write_text(json.dumps(dict(status="PASS",publication="10.1038/s41592-019-0667-5",
              publication_era_r_commit=COMMIT,files=items),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);collect(p.parse_args().root)
