# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise unmodified AoUPRS using Hail on generated data. Use Java 11 and a fresh private folder."""
import csv
from importlib.metadata import version
from pathlib import Path
import sys
import AoUPRS
import hail as hl
from fixture import generate, MODES, TRAITS


def reference(root: Path):
    if version("aouprs") != "0.2.6" or version("hail") != "0.2.139":
        raise RuntimeError("Use AoUPRS 0.2.6 and Hail 0.2.139")
    data = root / "data"
    generate(data)
    hl.init(master="local[2]", default_reference="GRCh38", log=str(root/"hail.log"),
            tmp_dir=(root / "hail-tmp").as_uri(), local_tmpdir=str(root),
            spark_conf={"spark.ui.enabled": "false", "spark.driver.bindAddress": "127.0.0.1",
                        "spark.sql.shuffle.partitions": "2"})
    try:
        mt = hl.import_vcf(str(data / "calls.vcf"), reference_genome="GRCh38", min_partitions=1)
        mt = mt.select_cols().select_rows().select_entries("GT").repartition(1)
        # A valid, disjoint single-base reference block. Scoring must read only variant_data.
        ref = mt.filter_rows(mt.locus.position == 11)
        ref = ref.key_rows_by(locus=hl.locus("chr1", 1)).select_rows()
        ref = ref.select_entries(END=1, LEN=1, GT=hl.call(0, 0))
        sparse = mt.filter_entries(hl.is_defined(mt.GT))
        v7 = sparse.annotate_entries(LA=hl.range(hl.len(sparse.alleles)))
        special = sparse.locus.position == 11
        v8 = sparse.select_entries(
            LGT=hl.if_else(special, hl.downcode(sparse.GT, 2), sparse.GT),
            LA=hl.if_else(special, hl.array([0, 2]), hl.range(hl.len(sparse.alleles))))
        for mode, source in zip(MODES, [mt, v7, v8]):
            if mode != "mt":
                source = hl.vds.VariantDataset(ref, source)
            for trait in TRAITS:
                target = root / mode / trait
                (target / "score").mkdir(parents=True)
                print("Running", mode, trait, flush=True)
                score = AoUPRS.calculate_prs_mt if mode == "mt" else AoUPRS.calculate_prs_vds
                score(source, trait, str(data / (trait + "_weights.csv")), str(target),
                      save_found_variants=True)
                path = target / "hail" if mode == "mt" else target / "hail" / trait
                table = hl.read_table(str(path))
                with (target / "exact.csv").open("x", encoding="utf8", newline="") as f:
                    t = csv.writer(f, lineterminator="\n")
                    t.writerow(["s", "sum_weights", "N_variants"])
                    for row in table.collect():
                        t.writerow([row.s, row.sum_weights, row.N_variants])
    finally:
        hl.stop()


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve()
    root.mkdir()
    reference(root)
