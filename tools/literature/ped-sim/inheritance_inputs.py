"""Build equivalent explicit pedigrees and ped-sim definitions for testing Poisson inheritance."""
import argparse
from pathlib import Path

LENGTHS = (10, 50, 120, 200)
CUTS = (0, 8, 12, 16, 20)
REPS = 2000
SEED = 13681941
LINE = ["line" + c for c in "ABCD"]
COLL = ["coll" + c for c in "ABCDE"]
CLASSES = LINE + ["half", "sib"] + COLL


def design(kind):
    people = []

    def founder(name):
        people.append((name, "0", "0"))
        return name

    def child(name, father, mother):
        people.append((name, father, mother))
        return name

    father, mother = founder("F"), founder("M")
    if kind in LINE:
        k = LINE.index(kind) + 1
        current = father
        for j in range(1, k + 1):
            current = child("C" + str(j), current, mother if j == 1 else founder("U" + str(j)))
        lines = [f"{j} {int(j in (1, k + 1))} 1" for j in range(1, k + 2)]
        return people, (father, current), k + 1, lines, ("g1-b1-i1", f"g{k+1}-b1-i1")
    first = child("A", father, mother)
    second = child("B", father, founder("U") if kind == "half" else mother)
    if kind == "half":
        return people, (first, second), 2, ["1 0 1", "2 1 2 1:1 2:1"], ("g2-b1-i1", "g2-b2-i1")
    if kind == "sib":
        return people, (first, second), 2, ["1 0 1", "2 2 1"], ("g2-b1-i1", "g2-b1-i2")
    depth = COLL.index(kind) + 1
    current = second
    for j in range(1, depth + 1):
        current = child("C" + str(j), current, founder("U" + str(j)))
    lines = ["1 0 1", "2 1 2 1n"]
    lines.extend(f"{j} {int(j == depth + 2)} 1 1:1" for j in range(3, depth + 3))
    return people, (first, current), depth + 2, lines, ("g2-b2-i1", f"g{depth+2}-b1-i1")


def generate(folder, replicates):
    folder.mkdir()
    definitions = []
    ped = ["id\tfather\tmother"]
    requested = ["id1\tid2"]
    for kind in CLASSES:
        people, pair, depth, lines, _ = design(kind)
        definitions.extend([f"def {kind} {replicates} {depth}", *lines, ""])
        def name(x):
            return kind + "_" + x if x != "0" else x
        ped.extend("\t".join(map(name, row)) for row in people)
        requested.append("\t".join(map(name, pair)))
    tmap = [f"{i}\t{bp}\t{cm}" for i, length in enumerate(LENGTHS, 1)
            for bp, cm in ((1, 0), (1 + length * 1000000, length))]
    for file, rows in (("families.def", definitions), ("pedigree.tsv", ped),
                       ("pairs.tsv", requested), ("map.txt", tmap)):
        (folder / file).write_text("\n".join(rows) + "\n", encoding="utf8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--replicates", type=int, default=REPS)
    args = p.parse_args()
    if args.replicates < 1:
        p.error("--replicates must be positive")
    generate(args.folder, args.replicates)
