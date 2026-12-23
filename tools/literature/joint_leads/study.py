"""Deterministic artificial participant data for a joint GWAS regression audit."""
import csv
import random
import sys
from pathlib import Path


def make_example(directory):
    root = Path(directory)
    root.mkdir()
    rng = random.Random(41044249)

    def write(name, header, data):
        with (root / name).open("w", encoding="utf-8", newline="") as stream:
            out = csv.writer(stream, delimiter="\t", lineterminator="\n")
            out.writerow(header)
            out.writerows(data)

    keys = [f"v{i+1}" for i in range(14)]
    effects = [.75, -.65, .50] + [0.] * 11
    z = [15, -13, 10] + [0] * 11
    write("variants.tsv", ["variant_id", "marker", "allele0", "allele1", "beta", "se", "log10p"],
          [[k, f"chr1:{100+i}_A_G", "A", "G", effects[i], .05, [50, 38, 23][i] if i < 3 else 0]
           for i, k in enumerate(keys)])
    assert [round(b/.05) for b in effects] == z
    write("ld.tsv", ["variant_id", *keys], [[k]+[int(k == x) for x in keys] for k in keys])
    rows = []
    for j in range(600):
        age, sex = rng.randrange(40, 70), rng.randrange(2)
        pc = [rng.gauss(0, 1) for _ in range(10)]
        a, b, c = [rng.randrange(3) for _ in range(3)]
        # Loss of the third lead lets the final fit recover rows with missing v3 dosage.
        y = (.75 if j >= 120 else -1.) * a - .65*b + .01*age + .15*sex + .07*pc[1] + rng.gauss(0, .45)
        rows.append([f"s{j+1}", y if j != 125 else "NA", age, sex, *pc,
                     a, b if j != 130 else "NA", c if j >= 120 else "NA"])
    write("samples.tsv", ["sample", "phenotype", "age", "sex", *[f"pc{i+1}" for i in range(10)],
                          "v1@G", "v2@G", "v3@G"], rows)
    write("filter.tsv", ["variant_id", "beta", "log10p", "joint_beta", "joint_p"], [
        ["a", -.4, 7.301, -.41, 4e-8], ["b", .4, 7.3, .4, 1e-12], ["c", 4, 9, 3, 1e-9],
        ["d", 4, 9, 5, 1e-9], ["e", .4, "Inf", -.4, 0], ["f", .4, 8, .4, 5e-8],
    ])


if __name__ == "__main__":
    make_example(sys.argv[1])
