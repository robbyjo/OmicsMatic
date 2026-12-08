"""Build the public human, released simulation and P180 numerical comparison designs."""
import argparse
import json
import shutil
import tarfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("work", "original", "study"):
        parser.add_argument("--" + flag, required=True, type=Path)
    paths = parser.parse_args()
    root = paths.work
    cases = []
    origins = root / "inputs"
    origins.mkdir(exist_ok=True)
    t = [0, 10, 35, 75, 140]
    ne = [12000, 5000, 24000, 3500, 17000]
    for pop in ("CEU", "FIN"):
        prefix = pop.lower()
        base = dict(hist=str(root / pop / "HIST"), samples=99, regions=str(root / "ref/four-arms.tsv"),
                    filter=False, min=2, max=50, t=t, ne=ne)
        profiles = [
            ("intervals", "predict", {}),
            ("annual", "predict", dict(representation="exponential", sigma2=.005)),
            ("constant", "fit-constant", {}),
            ("map", "fit-history", dict(t=[0,20,60], ne=[25000,25000,25000], sigma2=.005)),
            ("trim-poisson", "predict", dict(trim=.25, min=2.5, max=7.75, dispersion="poisson")),
            ("jackknife", "predict", dict(filter=True, min=2, max=10)),
        ]
        for label, op, changes in profiles:
            cases.append(dict(base, **{"name":prefix+"-"+label,"op":op,**changes}))

    def measured(name, path, n, low):
        target = origins / name
        if not target.exists():
            shutil.copytree(path, target)
        return dict(hist=str(target), samples=n, min=low, max=50, filter=False, t=t, ne=ne)

    simulated = measured("const", paths.original/"src/tests/files/const_test_ibd/IBD",256,2)
    for label, op, changes in (
        ("truth","predict",dict(t=[0],ne=[20000])),
        ("constant","fit-constant",{}),
        ("filtered","predict",dict(filter=True, t=[0],ne=[20000])),
    ):
        cases.append(dict(simulated, **{"name":"const-"+label,"op":op,**changes}))
    bottle = measured("bottleneck", paths.original/"direct/bottleneck-hist/HIST",256,2)
    with tarfile.open(paths.original/"refs/demographies.tar.gz") as src:
        truth = [line.decode().split() for line in src.extractfile("BigBottleneck.demo")]
    epochs = [(int(x),float(y)) for row in truth if len(row)==2 for x,y in [row]]
    for label, op, changes in (
        ("trajectory","predict",dict(t=[x[0] for x in epochs],ne=[x[1] for x in epochs])),
        ("constant","fit-constant",{}),
        ("map","fit-history",dict(t=[0,20,60,100],ne=[20000]*4,sigma2=.005)),
    ):
        cases.append(dict(bottle, **{"name":"bottleneck-"+label,"op":op,**changes}))
    for group,n in (("Central",13),("Eastern",7),("Western",11),("Sasun",5)):
        base = measured("p180-"+group,paths.study/"cohorts"/group/"HIST",n,3)
        for label,op,changes in (("intervals","predict",{}),("constant","fit-constant",{})):
            cases.append(dict(base, **{"name":"p180-"+group.lower()+"-"+label,"op":op,**changes}))
    for case in cases:
        fname = case["name"] + ".tsv"
        (origins / fname).write_text("generation\tne_haploid\n"+"".join(f"{x}\t{y}\n" for x,y in zip(case["t"],case["ne"])))
        case["history"] = str(origins / fname)
    (root / "cases.json").write_text(json.dumps(cases, indent=2)+"\n")


if __name__ == "__main__":
    main()
