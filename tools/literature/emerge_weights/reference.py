# SPDX-License-Identifier: GPL-3.0-or-later
"""Produce ordered point-liftover digests using Hail 0.2.130 on the public eMERGE inputs."""
import csv
import hashlib
import json
from pathlib import Path

TRAITS = ("asthma", "ckd", "coronary_heart_disease", "hypercholesterolemia", "breast_cancer", "prostate_cancer")
CHAIN = "grch37_to_grch38.over.chain.gz"


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def update(h, record, chrom, pos, target, start, strand):
    h.update(f"{record}\t{chrom}\t{pos}\t{target}\t{start}\t{strand}\n".encode())


def compare(inputs, folder):
    import hail as hl

    from importlib.metadata import version
    if version("hail") != "0.2.130":
        raise ValueError(f"Need Hail 0.2.130 for the pinned comparison, found {version('hail')}")
    folder.mkdir()
    chain = inputs / CHAIN
    results = {"hail": version("hail"), "chain_sha256": sha(chain), "tables": {}}
    coords = folder / "loci.tsv"
    with coords.open("x", newline="") as out:
        out.write("model\trecord\tchrom\tpos\n")
        for trait in TRAITS:
            path = inputs / (trait + "_PRS_weights.txt")
            with path.open(encoding="utf-8-sig") as source:
                next(source)
                for i, fields in enumerate(csv.reader(source, delimiter="\t"), 1):
                    out.write(f"{trait}\t{i}\t{fields[3]}\t{fields[4]}\n")
            results["tables"][trait] = {"sha256": sha(path), "rows": i}
    hl.init(master="local[2]", quiet=True, log=str(folder / "hail.log"),
            spark_conf={"spark.ui.enabled": "false", "spark.driver.bindAddress": "127.0.0.1"})
    try:
        hl.get_reference("GRCh37").add_liftover(str(chain), hl.get_reference("GRCh38"))
        t = hl.import_table(str(coords), types={"pos": hl.tint32})
        lifted = hl.liftover(hl.locus(t.chrom, t.pos, "GRCh37"), "GRCh38", include_strand=True)
        t = t.annotate(target=lifted.result.contig, start=lifted.result.position,
                       strand=hl.if_else(lifted.is_negative_strand, "-", "+"))
        projected = folder / "projected.tsv"
        t.export(str(projected))
    finally:
        hl.stop()
    with projected.open() as file:
        rows = csv.DictReader(file, delimiter="\t")
        for trait, values in results["tables"].items():
            h = hashlib.sha256()
            missing = reverse = 0
            for i in range(1, values["rows"] + 1):
                row = next(rows)
                assert row["model"] == trait and int(row["record"]) == i
                missing += row["target"] == "NA"
                reverse += row["strand"] == "-"
                update(h, i, row["chrom"], row["pos"], row["target"], row["start"], row["strand"])
            values.update(mapping_sha256=h.hexdigest(), unmapped=missing, negative_strand=reverse)
        assert next(rows, None) is None
    (folder / "hail.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    import sys
    compare(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
