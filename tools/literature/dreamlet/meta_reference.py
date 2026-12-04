"""Prepare released cortical consensus estimates and a separate multiple-study arithmetic control."""
import csv
import gzip
import io
import math
import zipfile

with open("meta-input.tsv", "w", newline="") as dest:
    writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
    writer.writerow(["study", "ID", "assay", "logFC", "t"])
    with zipfile.ZipFile("cortical-tables.zip") as archive:
        name, = [n for n in archive.namelist() if n.endswith("Table6.csv.gz") and "__MACOSX" not in n]
        with archive.open(name) as stream, gzip.GzipFile(fileobj=stream) as inner:
            seen = set()
            for row in csv.DictReader(io.TextIOWrapper(inner)):
                key = (row["ID"], row["assay"])
                if row["coef"] != "dx_AD" or key in seen:
                    continue
                beta, se = float(row["estimate"]), float(row["std.error"])
                if not math.isfinite(beta) or not math.isfinite(se) or se <= 0 or beta == 0:
                    continue
                # The public table is already pooled. Test singleton behavior at its released precision.
                writer.writerow(["published_consensus", *key, beta, beta / se])
                seen.add(key)
                if len(seen) == 256:
                    break
            assert len(seen) == 256
    for i in range(64):
        for j in range(2 + i % 4):
            beta = (-1)**(i+j) * (i + 2*j + 1) / 13
            se = (2 + (i + 3*j) % 17) / 8
            writer.writerow([f"control{j}", f"arithmetic{i}", "numeric-control", beta, beta/se])
