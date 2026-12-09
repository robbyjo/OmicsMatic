"""Run the MosCoverY sensitivity study through the packaged CLI and audit every match."""
import argparse
import json
import subprocess
from pathlib import Path

from exon_neighbours import audit, sha, table
from threshold_sensitivity import compare, prepare


def pair_keys(path):
    return {(r["treated_id"],r["control_id"],int(r["round"]),str(r["subclass"]))
            for r in table(path)}


def qualify(args):
    args.stage.mkdir()
    strict = args.stage/"strict.tsv"
    selection = prepare(args.data,args.counts,strict)
    before = sha(args.jar)
    saved = audit(args.data,args.units,args.pairs)
    historical_pairs = pair_keys(args.pairs)
    reports = {}
    for rule, data in (("inclusive",args.data),("strict",strict)):
        assembled = {}
        pairsets = {}
        for engine, command in (("native","nearest"),("original","original")):
            product = args.stage/(rule+"-"+engine)
            invocation = [args.java,"-jar",str(args.jar),"matchit",command,"--data",str(data),"--id","id",
                          "--treatment","chrY","--covariates","GC,length","--ratio","100","--discard","control",
                          "--calipers","GC=0.01,length=5","--out",str(product)]
            if engine=="original":
                invocation += ["--release","4.7.2","--rscript",args.rscript]
            subprocess.run(invocation,check=True)
            assembled[engine] = audit(data,product/"units.tsv",product/"pairs.tsv")
            pairsets[engine] = pair_keys(product/"pairs.tsv")
        if pairsets["native"]!=pairsets["original"]:
            raise ValueError(rule+" pair identities, subclass labels or rounds differ by engine")
        if rule=="inclusive" and pairsets["native"]!=historical_pairs:
            raise ValueError("Released historical match differs from the packaged results")
        reports[rule] = assembled
    sensitivities = {}
    for engine in ("native","original"):
        sensitivities[engine]=compare(args.stage/("inclusive-"+engine)/"pairs.tsv",
                                      args.stage/("strict-"+engine)/"pairs.tsv",strict)
    if sha(args.jar)!=before:
        raise ValueError("Packaged executable changed during the comparison")
    numerical_keys = [k for k,v in sensitivities["native"].items() if isinstance(v,(int,float))]
    if any(sensitivities["native"][k]!=sensitivities["original"][k] for k in numerical_keys):
        raise ValueError("The threshold comparison differs by engine")
    return dict(status="PASS",package_sha256=before,source_release="MatchIt 4.7.2",
                script_sha256={n:sha(Path(__file__).with_name(n)) for n in
                               ("exon_neighbours.py","threshold_sensitivity.py","qualify_neighbours.py")},
                source_projection=selection,historical=saved,packaged=reports,
                threshold_comparison=sensitivities)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("data","counts","units","pairs","jar","stage","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    args=parser.parse_args()
    with args.out.open("x") as file:
        try:
            result=qualify(args)
            json.dump(result,file,indent=2,allow_nan=False)
            file.write("\n")
        except Exception:
            file.close()
            args.out.unlink()
            raise
