"""Compare packaged chromosome scoring with Peakachu 2.3 on a human contact map."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_hits(path):
    import numpy as np
    values = {}
    for line in path.read_text().splitlines():
        row = line.split("\t")
        assert len(row) == 8 and row[0] == row[3]
        key = tuple(row[:6])
        assert key not in values and np.isfinite([float(row[6]), float(row[7])]).all()
        values[key] = (float(row[6]), float(row[7]))
    return values


def main(a):
    import numpy as np
    import cooler
    import joblib
    from peakachu import scoreUtils, utils

    a.out.mkdir()
    if digest(a.model) != a.trusted_model_sha256:
        raise ValueError("Unexpected source model digest")
    model = joblib.load(a.model)
    lib = cooler.Cooler(str(a.map))
    chrom = a.chromosome
    raw = utils.tocsr(lib.matrix(balance=False, sparse=True).fetch(chrom))
    width = (int(np.sqrt(len(model.feature_importances_))) - 1) // 2
    signal = raw if a.weight == "raw" else utils.tocsr(lib.matrix(balance=a.weight, sparse=True).fetch(chrom))
    weights = None if a.weight == "raw" else lib.bins().fetch(chrom)[a.weight].values
    x = scoreUtils.Chromosome(signal, model, raw_M=raw, weights=weights, lower=a.lower,
                              upper=a.upper, cname="chr" + chrom.lstrip("chr"), res=lib.binsize, width=width)
    prob, selected = x.score(thre=a.minimum_prob)
    original = a.out / "direct.bedpe"
    x.writeBed(str(original), prob, selected)
    dest = a.out / "native"
    run = subprocess.run(["java","-Xmx8g","-jar",str(a.jar),"peakachu","score-chromosome",
                          "--map",str(a.map),"--chromosome",chrom,"--forest",str(a.forest),
                          "--weight",a.weight,"--lower",str(a.lower),"--upper",str(a.upper),
                          "--minimum-prob",str(a.minimum_prob),"--out",str(dest)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (a.out / "native.log").write_text(run.stdout)
    run.check_returncode()
    expected = np.loadtxt(dest / "distance-expected.tsv", skiprows=1, ndmin=2)
    assert np.array_equal(expected[:,0], np.arange(len(x.exp_arr)))
    np.testing.assert_allclose(expected[:,1], x.exp_arr, atol=1e-12, rtol=2e-12)
    left, right = read_hits(original), read_hits(dest / "scores.bedpe")
    assert left and list(left) == list(right), (len(left),len(right),len(set(left)^set(right)))
    source, native = np.array(list(left.values())), np.array(list(right.values()))
    np.testing.assert_allclose(source[:,0],native[:,0],atol=2e-14,rtol=0)
    np.testing.assert_allclose(source[:,1],native[:,1],atol=1e-12,rtol=2e-12)
    report = {"status":"PASS","chrom":chrom,"resolution":int(lib.binsize),"weight":a.weight,
              "lower":a.lower,"upper":a.upper,"minimum_probability":a.minimum_prob,
              "model_sha256":a.trusted_model_sha256,"portable_forest_sha256":digest(a.forest),
              "map_sha256":digest(a.map),"jar_sha256":digest(a.jar),"candidates":int(x.ridx.size),
              "shared_ordered_pixels":len(left),"expected_distances":len(x.exp_arr),
              "max_abs_background_difference":float(np.max(np.abs(x.exp_arr-expected[:,1]))),
              "max_abs_probability_difference":float(np.max(np.abs(source[:,0]-native[:,0]))),
              "max_abs_center_signal_difference":float(np.max(np.abs(source[:,1]-native[:,1]))),
              "direct_bedpe_sha256":digest(original),"native_bedpe_sha256":digest(dest / "scores.bedpe")}
    (a.out / "comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","map","model","forest","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--trusted-model-sha256",required=True)
    p.add_argument("--chromosome",required=True)
    p.add_argument("--weight",required=True)
    p.add_argument("--lower",type=int,default=6)
    p.add_argument("--upper",type=int,default=300)
    p.add_argument("--minimum-prob",type=float,default=0.5)
    main(p.parse_args())
