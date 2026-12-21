"""Four-trait, ten-interval independence check at the P077 study dimension."""
import argparse
import csv
from itertools import combinations, zip_longest
import json
import math
from pathlib import Path
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory
from controls import require, sha256


def admissible():
    # Inclusion-exclusion over missing joint causal states. A zero off-diagonal
    # covariance does not exempt a pair from the MTAG joint-mass requirement.
    pairs = [x | y for x, y in combinations((1, 2, 4, 8), 2)]
    total = 0
    for size in range(len(pairs)+1):
        for absent in combinations(pairs, size):
            allowed = sum(all((state & pair) != pair for pair in absent) for state in range(16))
            total += (-1)**size * math.comb(10+allowed-1, 10)
    return total


def check(jar, java, root):
    def diagonal(values):
        return "".join(" ".join(str(x if i == j else 0) for j, x in enumerate(values))+"\n"
                       for i in range(4))
    sizes = [32000, 58000, 64000, 127000]
    omega = [0.00001, 0.00004, 0.00002, 0.00003]
    (root/"omega").write_text(diagonal(omega))
    (root/"sigma").write_text(diagonal([1]*4))
    header = "variant\tZ1\tN1\tZ2\tN2\tZ3\tN3\tZ4\tN4\n"
    body = "".join(f"v{i}"+"".join(f"\t{z}\t{n}" for n in sizes)+"\n" for i,z in enumerate([2,-3,0]))
    (root/"input.tsv").write_text(header+body)
    subprocess.run([java, "-Xmx384m", "-jar", jar.resolve(), "mtag-tools", "maxfdr", "--omega", "omega",
                    "--sigma", "sigma", "--input", "input.tsv", "--out", "run"], check=True, cwd=root,
                   timeout=1200)
    # Independent traits reduce the model to a two-component mixture per marginal.
    p = 5e-8
    z = -NormalDist().inv_cdf(p/2)
    def expected(t, m):
        null = (1-m/10)*p
        alt = (m/10)*math.erfc(z/math.sqrt(2*(1+sizes[t]*omega[t]*10/m)))
        return null/(alt+null)
    lookup = [{m: expected(t,m) for m in range(1,11)} for t in range(4)]
    count, largest = 0, 0
    maxima = [0.0]*4
    folder = root/"run"
    masks = [[i for i in range(16) if i & bit] for bit in (8,4,2,1)]
    masses = {str(i/10).encode(): i for i in range(11)}
    with (folder/"prob_grid.txt").open("rb") as grid, (folder/"fdr_mat.txt").open("rb") as fdr:
        previous = []
        for g, f in zip_longest(grid, fdr):
            values = [masses[x] for x in g.split()]
            require(len(values) == 16 and sum(values) == 10 and previous < values, ("grid",count))
            previous = values
            observed = list(map(float, f.split()))
            require(len(observed) == 4, ("columns",count))
            for t, mask in enumerate(masks):
                m = sum(values[i] for i in mask)
                diff = abs(observed[t]-lookup[t][m])
                require(diff < 2e-11, (count,t,diff))
                largest = max(largest,diff)
                maxima[t] = max(maxima[t],observed[t])
            count += 1
    require(count == admissible(), ("admissible",count))
    with (folder/"summary.tsv").open() as f:
        summary = list(csv.DictReader(f,delimiter="\t"))
    require([float(row["max_fdr"]) for row in summary] == maxima, "maxima")
    return dict(jar_sha256=sha256(jar), synthetic=True, traits=4, intervals=10, candidates=math.comb(25,10),
                accepted=count, compared=count*4, max_abs_error=largest, maxima=maxima)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        result = check(args.jar, args.java, Path(temp))
    with args.out.open("x") as f:
        json.dump(result,f,allow_nan=False,indent=2)
        f.write("\n")
