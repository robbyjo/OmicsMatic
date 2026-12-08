"""Verify native sccomp sample/count preparation and the chemistry-adjusted P228 original model."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def counts(path):
    return sorted((r["sample"],r["cell_group"],int(r["count"]),r["condition"],r["chemistry"]) for r in rows(path))


def run(root, jar, prefix, compare):
    jarhash = hashlib.sha256(jar.read_bytes()).hexdigest()
    target = root / "qualified"
    target.mkdir(exist_ok=False)
    source = root / "private"
    env = {**os.environ, "PATH": str(prefix/"bin")+":"+os.environ["PATH"], "CMDSTAN":str(prefix/"bin/cmdstan")}
    def command(*args):
        subprocess.run([str(x) for x in args], check=True, env=env)
    designs = [k+"-"+q for k in ["qc_intersection","all_filtered_barcodes","qc_literal_and_exclusion"] for q in ["both","either"]]
    profiles = []
    for design in ["primary-cells", *designs]:
        is_raw = design == "primary-cells"
        label = designs[0] if is_raw else design
        original = source/(label+".tsv")
        output = target/design
        args = ["--cells",source/"cells.tsv","--cell-column","cell"] if is_raw else ["--counts",original]
        command("java","-jar",jar,"sccomp","prepare",*args,"--covariates","condition,chemistry","--out",output)
        expected = counts(original)
        assert counts(output/"counts.tsv") == expected
        total=Counter()
        props=defaultdict(list)
        for s,group,num,condition,chemistry in expected:
            total[s]+=num
        for s,group,num,condition,chemistry in expected:
            if group=="cycling_and_RG_markers":
                props[condition].append(num/total[s])
        assert {r["sample"]:int(r["exposure"]) for r in rows(output/"samples.tsv")} == total
        profiles.append(dict(design=design,sample_count=len(total),observations=len(expected),exposure=sum(total.values()),
                             mean_fraction_cycling_and_RG_markers={k:sum(v)/len(v) for k,v in props.items()}))
    assert (target/"primary-cells/counts.tsv").read_bytes()==(target/(designs[0]+"/counts.tsv")).read_bytes()
    assert len(rows(source/"cells.tsv"))==profiles[0]["exposure"]
    output=target/"original"
    command("java","-jar",jar,"sccomp","original","--counts",source/"qc_intersection-either.tsv","--composition","~chemistry + condition",
            "--variability","~1","--method","hmc","--remove-outliers","true","--seed","719","--max-sampling-iterations","1000",
            "--cores","2","--rscript",prefix/"bin/Rscript","--cmdstan",prefix/"bin/cmdstan","--out",output)
    comparison=target/"comparison.tsv"
    command(prefix/"bin/Rscript","--vanilla",compare,source/"extra/direct",output,comparison)
    result={k:(v=="TRUE" if v in ("TRUE","FALSE") else int(v)) for k,v in rows(comparison)[0].items()}
    cond=[dict(group=r["cell_group"],effect=float(r["c_effect"]),FDR=float(r["c_FDR"])) for r in rows(output/"results.tsv") if r["parameter"]=="conditionSMS"]
    return dict(status="PASS",jar_sha256=jarhash,prepare_profiles=len(profiles),preparation=profiles,
                direct_package_fit=result,secondary_model=dict(composition="~chemistry + condition",variability="~1",seed=719,
                observational_marker_definition="either TOP2A or MKI67 detected and at least one of GLI3,VIM,TNC; four joint categories",
                parent_source="sccomp 2.0.0",condition_effects=cond),
                pilot="Initial worker reproduced numerical results, but its posterior draw export omitted iteration and lacked chain values. The final comparison checks both fields against the direct original.",
                scope="Six actual human organoid lines, one library per line. Native grouped counts and exposures were compared to direct matrix tabulations. The posterior is a new fit on explicit marker groups.")


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    for arg in ["root","jar","prefix","compare"]:p.add_argument(arg,type=Path)
    args=p.parse_args()
    r=run(*(x.resolve() for x in (args.root,args.jar,args.prefix,args.compare)))
    (args.root/"STUDY-PACKAGE.json").write_text(json.dumps(r,indent=2)+"\n")
