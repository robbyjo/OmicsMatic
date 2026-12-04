"""Summarize MetaSTAAR benchmark source tables and compare their explicitly labelled stages."""
import csv
import hashlib
from pathlib import Path


def read_benchmarks(directory):
    def read(name):
        with (directory / name).open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))
    ttn = read("fig4.csv")
    extended = read("extfig3.csv")
    samples = [10000, 50000, 100000, 179176]
    assert [int(float(row["sample_size"])) for row in ttn] == samples
    assert [int(float(row["sample"])) for row in extended] == samples
    stages = {"scores": ("metastaar_time_step2_sec", "metasaige_time_step2_sec"),
              "weighted_ld": ("metastaar_time_cov_sec", "metasaige_time_step3_sec"),
              "meta": ("metastaar_time_meta_sec", "metasaige_time_meta_sec")}
    times = []
    for n, row in zip(samples, ttn):
        stage = {name: {"metastaar_s": float(row[a]), "metasaige_s": float(row[b]),
                        "ratio": float(row[a]) / float(row[b])} for name, (a, b) in stages.items()}
        times.append({"samples": n, "stages": stage})
    return {"fig4_field_pairs": stages, "fig4_measured_times": times,
            "reported_speedups_at_179176": {"scores": 8.1, "weighted_ld": 6.5, "meta": 24.7},
            "extended_nums_from_deposit": [int(r["num_variants"]) for r in extended],
            "methods_reported_MSH6_variants": 990,
            "identical_extended_data_3_and_7": (directory / "extfig3.csv").read_bytes() == (directory / "extfig7.csv").read_bytes(),
            "table_sha256": {n: hashlib.sha256((directory / n).read_bytes()).hexdigest()
                             for n in ["fig4.csv", "extfig3.csv", "extfig7.csv"]}}


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(read_benchmarks(parser.parse_args().directory),indent=2))
