"""Generate the small public CELLECT v1.3.0 boundary control, with no study data."""
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    directory = args.directory
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "sizes.txt").write_text("22 100000\n", encoding="ascii")
    genes = [
        ("ENSG00000000001", 10, 16390),
        ("ENSG00000000002", 16390, 16395),
        ("ENSG00000000003", 16395, 18000),
        ("ENSG00000000004", 17900, 18050),
        ("ENSG00000000005", 18010, 18015),
        ("ENSG00000000004", 17990, 18080),
        ("ENSG00000000006", 99800, 99950),
    ]
    (directory / "genes.txt").write_text("".join(
        f"{gene}\t22\t{start}\t{end}\t+\tGene{n}\n"
        for n, (gene, start, end) in enumerate(genes)), encoding="ascii")
    (directory / "specificity.csv").write_text(
        "gene,Z,A\n"
        "ENSG00000000001,0.9,0.8\n"
        "ENSG00000000001,0.1,0.85\n"
        "ENSG00000000002,0.6,0.7\n"
        "ENSG00000000003,0.25,0.5\n"
        "ENSG00000000004,0.9,0\n"
        "ENSG00000000006.1,1,1\n", encoding="ascii")
    positions = [10,9,11,16389,16390,16391,16395,16396,17900,17901,
                 18000,18012,18014,18015,18079,18080,18081,16390,99800,99950,100000]
    (directory / "chr22.bim").write_text("".join(
        f"22\trs{n}\t0.0\t{bp}\tC\tA\n" for n, bp in enumerate(positions)),
        encoding="ascii")


if __name__ == "__main__":
    main()
