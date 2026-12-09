"""Run native and original-adapter comparisons on P134 CUMC data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


def main(a):
    root=a.output.resolve()
    root.mkdir()
    panel=a.panel.resolve()
    direct=a.direct.resolve()
    threshold,=direct.joinpath("calibration").glob("miThreshold_*.txt")
    candidate=a.candidate.resolve()
    common=["--expression",str(panel/"expression.tsv"),"--regulators",str(panel/"regulators.txt")]
    original=["--jar",str(a.jar.resolve()),"--java8",str(a.java8.resolve()),"--pvalue","1e-8","--seed","1",
              "--threads","1","--heap-mb","1536","--calibration",str(threshold)]
    cli=[str(a.java.resolve()),"-Xmx1536m","-jar",str(candidate),"aracne-ap"]
    jobs={"native-dpi":["infer",*common,"--mi-threshold",threshold.read_text().strip()],
          "native-no-dpi":["infer",*common,"--mi-threshold",threshold.read_text().strip(),"--no-dpi"],
          "native-prune-original":["dpi","--edges",str(direct/"no-dpi"/"nobootstrap_network.txt")],
          "original-dpi":["infer-original",*common,*original],
          "original-no-dpi":["infer-original",*common,*original,"--no-dpi"],
          "original-consensus":["network-original",*common,*original,"--bootstraps","100"]}
    def run(name):
        with (root/(name+".log")).open("xb") as log:
            subprocess.run(cli+jobs[name]+["--out",str(root/name)],cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
        if not(root/name/"network.tsv").is_file():
            raise ValueError("Missing network: "+name)
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(run,jobs))
    result={"candidate_sha256":hashlib.sha256(candidate.read_bytes()).hexdigest(),
            "calibration_sha256":hashlib.sha256(threshold.read_bytes()).hexdigest(),
            "modes":{name:hashlib.sha256((root/name/"network.tsv").read_bytes()).hexdigest() for name in jobs}}
    with (root/"PACKAGED.json").open("x") as out:
        json.dump(result,out,indent=2)
        out.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("panel","direct","output","candidate","jar","java8","java"):
        p.add_argument("--"+name,required=True,type=Path)
    main(p.parse_args())
