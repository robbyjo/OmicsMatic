"""Verify Kernel SHAP importance against exact rational group sums, means and ranks."""
import argparse
import csv
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, header, rows):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def check(jar, out):
    out.mkdir()
    samples = ["s" + str(i) for i in range(18)]
    outputs = ["model A", "model B"]
    features = ["age", "PC1", "PC2", "MCA1", "MCA2", "PGS"]
    group = dict(zip(features, ["age", "PCs", "PCs", "MCA", "MCA", "PGS"]))
    stratum = {s: "Group " + str(i % 3) for i, s in enumerate(samples)}
    values = {}
    for (i, s), (j, output), (k, feature) in itertools.product(enumerate(samples), enumerate(outputs), enumerate(features)):
        values[s, output, feature] = Fraction(((i+1)*(k+2)+5*j) % 17 - 8, 8)
    data, groups, strata = (out / n for n in ["shap.tsv", "groups.tsv", "strata.tsv"])
    table(data, ["sample","output","feature","shap","se"],
          ((*key, float(val), "NA") for key, val in reversed(list(values.items()))))
    table(groups, ["feature","group"], group.items())
    table(strata, ["sample","stratum"], stratum.items())
    checks = {}
    for case, grouped, split in [("features",False,False),("groups",True,False),("strata",True,True)]:
        dest = out / case
        cmd = ["java", "-jar", str(jar), "kernelshap", "summarize", "--values", str(data), "--out", str(dest)]
        if grouped:
            cmd += ["--feature-groups", str(groups)]
        if split:
            cmd += ["--strata", str(strata)]
        subprocess.run(cmd, check=True)
        observed = {}
        with (dest/"importance.tsv").open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                key = row["stratum"], row["output"], row["feature_group"]
                assert key not in observed
                observed[key] = int(row["samples"]), float(row["mean_abs_shap"]), int(row["rank"])
        expected = {}
        for pop, output in itertools.product(sorted(set(stratum.values())) if split else ["ALL"], outputs):
            people = [s for s in samples if not split or stratum[s] == pop]
            means = {}
            for name in sorted(set(group.values()) if grouped else features):
                members = [f for f in features if (group[f] if grouped else f) == name]
                signed = [sum(values[s,output,f] for f in members) for s in people]
                means[name] = sum(map(abs, signed)) / len(people)
            for name, mean in means.items():
                expected[pop,output,name] = len(people), float(mean), 1 + sum(v > mean for v in means.values())
        assert set(observed) == set(expected)
        max_error = 0.0
        for key, (n, value, rank) in expected.items():
            count, rate, order = observed[key]
            assert (count, order) == (n, rank) and math.isclose(rate,value,rel_tol=1e-14,abs_tol=1e-14), (case,key,observed[key],expected[key])
            max_error = max(max_error, abs(value-rate))
        checks[case] = dict(rows=len(expected), max_mean_abs_error=max_error, importance_sha256=sha(dest/"importance.tsv"))
    proof = dict(status="PASS", jar_sha256=sha(jar), validator_sha256=sha(Path(__file__)),
                 sample_count=len(samples), outputs=outputs, features=features, input_rows=len(values),
                 verifier="Exact rational signed sums, group means and competition ranks", cases=checks)
    with (out/"qualification.json").open("x") as stream:
        json.dump(proof, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    check(a.jar.resolve(), a.out.resolve())
