"""Build a deterministic score control. All genotypes and frequencies are synthetic."""
import csv
import random
from pathlib import Path


def panel(refs, dest):
    count = 48
    rng = random.Random(48211)
    first = None
    for label in ("A", "B"):
        with (refs / f"shaprs-pheno{label}_sumstats").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows) == 7 and all(r["Freq1.Hapmap"] == "X" for r in rows)
        keys = [(r["SNP"], r["pos"], r["A1"], r["A2"]) for r in rows]
        if first is None:
            first = keys
        assert keys == first
        with (dest / f"{label}.qassoc").open("w") as q:
            print("CHR SNP BP NMISS BETA SE R2 T P", file=q)
            for r in reversed(rows):
                print(r["chr"], r["SNP"], r["pos"], r["N"], r["b"], r["se"],
                      "NA", float(r["b"]) / float(r["se"]), r["p"], file=q)
            print("1 assoc_only 1300000 100 0.02 0.1 NA 0.2 0.84", file=q)

    (dest / "panel.fam").write_text("".join(f"F I{i} 0 0 0 -9\n" for i in range(count)))
    with (dest / "panel.bim").open("w") as bim, (dest / "panel.bed").open("wb") as bed, \
            (dest / "panel.frq").open("w") as frq:
        bed.write(b"\x6c\x1b\x01")
        print("CHR SNP A1 A2 MAF NCHROBS", file=frq)
        for j, (snp, pos, a1, a2) in enumerate(first):
            dosages = [sum(rng.random() < 0.12 + 0.04*j for _ in range(2)) for _ in range(count)]
            maf = sum(dosages) / (2*count)
            assert 0 < maf < 0.5
            print(1, snp, a1, a2, maf, 2*count, file=frq)
            if j % 2:
                a1, a2 = a2, a1
                dosages = [2-d for d in dosages]
            print(1, snp, 0, pos, a1, a2, file=bim)
            for i in range(0, count, 4):
                bed.write(bytes([sum((3, 2, 0)[d] << (2*k) for k, d in enumerate(dosages[i:i+4]))]))
        print("1 freq_only A G 0.25 96", file=frq)


if __name__ == "__main__":
    import sys
    panel(Path(sys.argv[1]), Path(sys.argv[2]))
