"""Verify native per-marker probabilities and interval endpoints on original paper inputs."""
import argparse
import json
import subprocess
from pathlib import Path
from native_compare import comparison, digest


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study-root",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--paper",choices=("P025","P071"),required=True)
    args=p.parse_args()
    case=args.paper
    iid,seed={"P025":("RNI013",951128800),"P071":("Zhaishan_1",2969464835)}[case]
    base=args.study_root
    args.out.mkdir(exist_ok=False,parents=True)
    result=args.out/"inference"
    cmd=["java","-Xmx6g","-jar",str(args.jar),"haproh","infer","--iid",iid,"--chrom","22",
         "--target",str(base/"targets"/case/"chr22"),"--reference",str(base/"refs/all1240/chr22.hdf5"),
         "--meta",str(base/"refs/all1240/meta_df_all.csv"),"--seed",str(seed),"--out",str(result)]
    with (args.out/"inference.log").open("x") as log:
        subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
    source=base/"calls/standard"/case/iid/"chr22"/iid/"chr22"
    report={"paper":case,"chromosome":22,"reference_haplotypes":5008,"seed":seed,
            "jar_sha256":digest(args.jar),**comparison(result,source)}
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__=="__main__":
    main()
