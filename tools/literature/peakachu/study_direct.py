"""Run the published Peakachu 2.3 transfer models on measured P003 maps, then pool at prespecified cutoffs."""
import argparse
import hashlib
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

MODELS={
    "hic":("high-confidence.2billion.10kb.w6.pkl","e4872336b6be101bf736c0f7f8ca5f074ed86e8eeae15a49af3059dfdd17e3d7"),
    "plac":("H3K4me3-PLAC-peakachu-pretrained.125million.5kb.pkl","534b02c39d4853620853aa6ecb6cb2bd0be86fc2156efebc3924f840c4413238"),
}
THRESHOLDS=("0.80","0.90","0.95")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["peakachu","models","maps","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--workers",type=int,default=3)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    for filename,expected in MODELS.values():
        assert sha(args.models/filename)==expected
    def one(map_dir):
        meta=json.loads((map_dir/"map.json").read_text())
        assert sha(map_dir/"chr.cool")==meta["projection_sha256"]
        plac=meta["assay"]=="HFF-PLAC"
        model,model_sha=MODELS["plac" if plac else "hic"]
        weight="raw" if plac else "weight"
        resolution=str(meta["resolution"])
        out=args.out/map_dir.name
        out.mkdir()
        def run(command,log):
            env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONHASHSEED="0")
            with (out/log).open("w") as f:
                subprocess.run(list(map(str,command)),stdout=f,stderr=subprocess.STDOUT,check=True,env=env)
        score=out/"scores.bedpe"
        run([args.peakachu,"score_chromosome","-r",resolution,"-p",map_dir/"chr.cool","-C",meta["chromosome"],
             "-m",args.models/model,"--clr-weight-name",weight,"-l","6","-u","300",
             "--minimum-prob","0.5","-O",score],"scores.log")
        record={"study":map_dir.name,"weight":weight,"model_sha256":model_sha,"source_map_sha256":meta["projection_sha256"],
                "scored_above_0_5":sum(1 for _ in score.open()),"scores_sha256":sha(score),"pooled":{}}
        for t in THRESHOLDS:
            path=out/("loops-"+t+".bedpe")
            run([args.peakachu,"pool","-i",score,"-o",path,"-r",resolution,"-t",t],"pool-"+t+".log")
            record["pooled"][t]={"loops":sum(1 for _ in path.open()),"sha256":sha(path)}
        return record
    with ThreadPoolExecutor(args.workers) as workers:
        rows=list(workers.map(one,sorted(d for d in args.maps.iterdir() if (d/"map.json").is_file())))
    assert len(rows)==5
    (args.out/"direct.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    main()
