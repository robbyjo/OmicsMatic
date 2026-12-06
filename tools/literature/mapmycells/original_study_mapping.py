"""Run a pinned original Allen mapping from prepared P018/P158 observer queries."""
import argparse
import json
from pathlib import Path

def run_original(paper, study_root, reference_dir, python, out):
    import os
    import subprocess
    out.mkdir(parents=True, exist_ok=False)
    tmp = out / "tmp"
    tmp.mkdir()
    config = {"query_path":str(study_root / paper / "query.h5ad"),"extended_result_path":str(out/"mapping.json"),
              "csv_result_path":str(out/"mapping.csv"),"tmp_dir":str(tmp),"drop_level":"CCN20230722_SUPT",
              "map_to_ensembl":paper.startswith("P018"),"cloud_safe":False,"verbose_csv":True,
              "query_markers":{"serialized_lookup":str(reference_dir/"mouse_markers_230821.json")},
              "precomputed_stats":{"path":str(reference_dir/"precomputed_stats_ABC_revision_230821.h5")},
              "type_assignment":{"bootstrap_iteration":100,"bootstrap_factor":0.5,"n_processors":4,
                                 "rng_seed":11235813,"chunk_size":10000,"n_runners_up":5,
                                 "min_markers":10,"normalization":"raw"}}
    path = out / "config.json"
    path.write_text(json.dumps(config,indent=2)+"\n")
    env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    with (out/"run.log").open("wb") as log:
        run=subprocess.run([str(python),"-m","cell_type_mapper.cli.from_specified_markers","--input_json",str(path)],
                           env=env,stdout=log,stderr=subprocess.STDOUT)
    if run.returncode:
        raise RuntimeError(f"Mapper exited {run.returncode}; see {out/'run.log'}")
    print("Completed original mapping",paper,flush=True)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("query_directory",type=Path)
    p.add_argument("reference_directory",type=Path)
    p.add_argument("mapper_python",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    query=args.query_directory.resolve(strict=True)
    run_original(query.name,query.parent,args.reference_directory.resolve(strict=True),
                 args.mapper_python.absolute(),args.out.resolve())
