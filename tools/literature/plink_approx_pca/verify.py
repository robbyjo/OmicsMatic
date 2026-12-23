"""Compare seeded Java PCA with PLINK 2 and independently verify the full-panel residuals."""
import argparse
import json
import runpy
import sys
from pathlib import Path

import numpy as np
from reference import inspect, read

HERE = Path(__file__).resolve().parent
artificial = runpy.run_path(str(HERE/"panel.py"))["artificial"]
EXACT = HERE.parent/"plink_genetic_pca"
sys.path.insert(0, str(EXACT))
from compare import ledgers, eigenvalues, coordinates, weights, compare_fields
from compare import table, numbers, half_unit, WEIGHTS, PROJECTION
from panel import prepare, sha, ROOT

launch = runpy.run_path(str(EXACT/"verify.py"))["launch"]
EXAMPLES = ROOT/"examples/plink-tools/pca"
HISTORICAL = {
    "historical.eigenvec": "7f6ac83101e6581d93c87a27795ef98b5050638af053a98b6f32296abccfb4d7",
    "historical.eigenval": "6e3a2e41e52ddbdce65262a73ee70130c164037bb4b90e7557ba78143b3e56a6",
}


def historical(folder, dest):
    """Require outputs from the pinned single-thread Linux command on the artificial control."""
    assert all(sha(folder/name)==digest for name,digest in HISTORICAL.items())
    lines = [s.split() for s in (folder/"historical.eigenvec").read_text().splitlines()]
    scores = read(dest/"eigenvectors.tsv")
    assert [s[:2] for s in lines[1:]] == [[r["fid"],r["iid"]] for r in scores]
    keys = [f"PC{i+1}" for i in range(20)]
    assert lines[0] == ["#FID","IID",*keys]
    printed = np.array([s[2:] for s in lines[1:]], dtype=float)
    native = np.array([[float(r[key]) for key in keys] for r in scores])
    signs = np.sign((native*printed).sum(axis=0))
    assert np.all(abs(signs)==1)
    coord = compare_fields(native*signs, printed, "historical coordinates", 1e-9)
    eigen = np.loadtxt(folder/"historical.eigenval")
    values = np.array([float(r["eigenvalue"]) for r in read(dest/"eigenvalues.tsv")])
    return dict(fields=int(printed.size+eigen.size), max_coordinate_error=coord, sha256=HISTORICAL,
                max_eigenvalue_error=compare_fields(values,eigen,"historical eigenvalues",1e-10))


def validate(settings, native, original, target):
    fitted, reference, variants = ledgers(native,original)
    k = int(settings["components"])
    # The exact comparator checks spectrum labels, descending order and separation.
    length = min(len(fitted),2*k*(k+1))
    values, eig = eigenvalues(native,original,length)
    signs, vec, a, b = coordinates(native,original,fitted,k)
    count, w = weights(native,original,"plink2",variants,values,signs)
    assert len(values)==k and len(fitted)>length
    assert "compressed spectrum" in (native/"WARNINGS.md").read_text()
    return dict(fitted=len(fitted), reference=reference, markers=len(variants), k=k,
                seed=int(settings["seed"]), compressed=length, sign_flips=int(np.sum(signs<0)),
                fields=(len(fitted)+1+count)*k, max_eigenvalue_error=eig,
                max_coordinate_error=vec, max_weight_error=w, native_orthogonality_error=a,
                original_orthogonality_error=b, independent=inspect(settings,native,target))


def large_case(args):
    """Preserve any differences outside the small-panel print check on a 5120-person fit."""
    folder = args.out/"large-control"
    artificial(folder, 5120, 512)
    settings = json.loads((EXAMPLES/"all-seed17.json").read_bytes())
    settings.update(bfile=folder/"panel", samples=folder/"samples.tsv", variants=folder/"variants.txt",
                    home=args.home)
    settings.update({"maximum-relative-eigen-residual":".05","missing-genotypes":"error",
                     "maximum-quality-products":"500000000"})
    original, native = args.out/"large-original", args.out/"large-java"
    launch(args,settings,original)
    del settings["home"]
    settings.update(engine="native")
    settings["pca-weights"] = "plink2"
    launch(args,settings,native)
    fitted, reference, variants = ledgers(native,original)
    assert len(fitted)==reference==5120 and len(variants)==512
    values, eig = eigenvalues(native,original,60)
    signs, vec, _, _ = coordinates(native,original,fitted,5)
    left, right = [table(path,"variant-weights",WEIGHTS,5) for path in (native,original)]
    assert len(left)==len(right)==1024
    for j,row in enumerate(variants):
        name, stage, a1, a2 = row[:4]
        for i, allele in enumerate((a2,a1)):
            expected = [name,stage,"1","PLINK2_REF_ALT",a2,a1,allele]
            assert left[2*j+i][:7]==right[2*j+i][:7]==expected
    a = numbers(left,7,"Java weights")*signs
    b = numbers(right,7,"PLINK weights")
    assert np.array_equal(a[::2],-a[1::2]) and np.array_equal(b[::2],-b[1::2])
    independent = inspect(settings,native,None)
    projection = numbers(table(native,"projection-weights",PROJECTION,5),6,"projection")
    assert np.allclose(a[::2],projection*signs*512*np.sqrt(values)/2,atol=1e-13,rtol=1e-13)
    delta = np.abs(a-b)
    excess = delta-np.minimum(half_unit(a),half_unit(b))
    outside = np.argwhere(excess>1e-9)
    # This separate stress test measures the discrepancy. Never include it in the
    # strict match count. A large difference is a failed verification.
    if outside.size:
        print("WARNING. Large-panel weight discrepancies. Inspect stress in checked.json."
              " Use the original PLINK results if exact printed weights are needed.",file=sys.stderr)
    if np.max(excess)>1e-8:
        raise ValueError("Large-panel weight error beyond the diagnostic bound")
    return dict(fitted=len(fitted), markers=len(variants), k=5, seed=17,
                max_eigenvalue_error=eig, max_coordinate_error=vec,
                coordinate_fields=25600, weight_fields=int(b.size), max_weight_error=float(delta.max()),
                max_weight_excess_over_rounding=float(excess.max()),
                outside_small_panel_check=len(outside), independent=independent,
                differences=[dict(row=int(i)+1,marker=left[i][0],component=int(j)+1,
                                  aligned_java=float(a[i,j]),printed=float(b[i,j])) for i,j in outside])


def verify(args):
    args.out.mkdir(parents=True,exist_ok=False)
    first = sha(args.jar)
    bench, control = args.out/"chr1", args.out/"control"
    provenance = prepare(args.inputs,bench)
    artificial(control)
    cases = {}
    for path in sorted(EXAMPLES.glob("*-seed*.json")):
        settings = json.loads(path.read_bytes())
        for key in ("bfile","samples","variants"):
            settings[key] = ROOT/settings[key]
        del settings["home"], settings["out"]
        cases[path.stem] = settings, EXAMPLES/"targets.tsv"
    assert len(cases)==4
    for tag, folder, k, seed, limit, target in [
            ("chr1-17",bench,5,17,".05",bench/"targets.tsv"),
            ("chr1-29",bench,5,29,".05",bench/"targets.tsv"),
            ("synthetic20",control,20,17,".01",None)]:
        settings = dict(cases["all-seed17"][0], bfile=folder/"panel", samples=folder/"samples.tsv",
                        variants=folder/"variants.txt",components=str(k),seed=str(seed))
        settings.update({"genome-build":"GRCh37" if folder==bench else "unspecified",
                         "maximum-relative-eigen-residual":limit, "missing-genotypes":"error",
                         "maximum-quality-products":"5000000000"})
        cases[tag] = settings,target
    results = {}
    for tag, (settings,target) in cases.items():
        original, native = args.out/(tag+"-original"), args.out/(tag+"-java")
        launch(args,dict(settings,home=args.home),original)
        options = dict(settings,engine="native")
        options["pca-weights"] = "plink2"
        if target:
            options["project-samples"] = target
        if options["missing-genotypes"]=="upstream":
            options["missing-genotypes"]="allow"
        launch(args,options,native)
        results[tag] = validate(options,native,original,target)
        if tag=="chr1-17":
            strict = dict(options)
            strict["maximum-relative-eigen-residual"] = ".01"
            launch(args,strict,args.out/"strict",2)
            assert "relative eigen-residual" in (args.out/"strict"/"WARNINGS.md").read_text()
        if tag=="all-seed17":
            for name, edits, code in [("bad-seed",{"seed":"0"},2),
                                      ("small-panel",{"components":"20"},2),
                                      ("missing-bed",{"bfile":args.out/"absent"},3)]:
                launch(args,dict(options,**edits),args.out/name,code)
            launch(args,dict(options),args.out/"repeat")
            for item in native.glob("*.tsv"):
                assert sha(item)==sha(args.out/"repeat"/item.name)
        print(tag,"passed",flush=True)
    for tag in ("all-seed","founders-seed","chr1-"):
        assert sha(args.out/(tag+"17-java")/"eigenvalues.tsv")!=sha(args.out/(tag+"29-java")/"eigenvalues.tsv")
    old = historical(args.legacy,args.out/"synthetic20-java") if args.legacy else "SKIPPED. Supply --legacy with verified PLINK 2 alpha 2.3 reports."
    stress = large_case(args)
    assert sha(args.jar)==first
    return dict(jar_sha256=first,stress=stress,panel=provenance,synthetic={p.name:sha(p) for p in sorted(control.iterdir())},
                validation=results,historical=old,numpy=np.__version__,
                numeric_fields=sum(row["fields"] for row in results.values()),
                projected_fields=sum(row["independent"]["projected"]*row["k"] for row in results.values()),
                recovery={"bad-seed":2,"small-panel":2,"strict":2,"missing-bed":3},repeat_tsv_equal=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions. Omit Python -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs","jar","home","out","legacy"):
        parser.add_argument("--"+name,type=lambda s:Path(s).resolve(),required=name!="legacy")
    parser.add_argument("--java",default="java")
    args = parser.parse_args()
    report = verify(args)
    (args.out/"checked.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(report["numeric_fields"], "printed fields checked.", report["historical"])
