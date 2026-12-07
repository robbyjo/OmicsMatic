"""Stream two published PGC GWAS releases and prepare private chromosome-specific MiXeR input."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import urlopen

from openpyxl import load_workbook


RELEASE = {
    "ADHD": (22564390, 40036684, 200588408, "ea57120c720e880e34f67f57483dcbb4"),
    "AN": (14671980, 28169271, 319213243, "74aa9e5cb4178ab6740678605fa19882"),
}
COHORTS = (40036702, "a261cca2af06c2c13fa2fd9e80814b34")


class DigestReader:
    def __init__(self, stream):
        self.stream = stream
        self.sha = hashlib.sha256()
        self.md5 = hashlib.md5()
        self.size = 0

    def read(self, size=-1):
        data = self.stream.read(size)
        self.sha.update(data)
        self.md5.update(data)
        self.size += len(data)
        return data


def url(file_id):
    return f"https://ndownloader.figshare.com/files/{file_id}"


def cohort_counts():
    file_id, expected = COHORTS
    with urlopen(url(file_id), timeout=120) as response:
        blob = response.read()
    if hashlib.md5(blob).hexdigest() != expected:
        raise ValueError("ADHD cohort metadata MD5 does not match its version-1 release.")
    sheet = load_workbook(io.BytesIO(blob), read_only=True, data_only=True)["cohortData"]
    cohorts = [(cases, controls) for _, cases, controls, *_ in sheet.values
               if isinstance(cases, int) and isinstance(controls, int)]
    if len(cohorts) != 13 or tuple(map(sum, zip(*cohorts))) != (38691, 186843):
        raise ValueError("Unexpected ADHD cohort metadata.")
    counts = defaultdict(set)
    for size in range(1, len(cohorts) + 1):
        for group in itertools.combinations(cohorts, size):
            counts[tuple(map(sum, zip(*group)))].add(sum(4*c*u/(c+u) for c, u in group))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait", choices=RELEASE, required=True)
    parser.add_argument("--chromosome", type=int, required=True, choices=range(1, 23))
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(mode=0o700, parents=True, exist_ok=False)
    trait, chromosome = args.trait, args.chromosome
    article, fid, source_bytes, source_md5 = RELEASE[trait]
    index = cohort_counts() if trait == "ADHD" else {}
    with urlopen(f"https://api.figshare.com/v2/articles/{article}/versions/1", timeout=60) as resp:
        file = next(x for x in json.load(resp)["files"] if x["id"] == fid)
    if (file["size"], file["computed_md5"], file["supplied_md5"]) != (source_bytes, source_md5, source_md5):
        raise ValueError("The Figshare release metadata do not match.")
    chr_token = str(chromosome).encode()
    full_n = max(index[(38691,186843)]) if trait == "ADHD" else 46321.9
    counts, sample_sizes = Counter(), Counter()
    seen = set()
    largest = 0
    with urlopen(url(fid), timeout=300) as response, (args.out/"trait.sumstats").open("x") as dest:
        content = DigestReader(response)
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["SNP", "CHR", "BP", "A1", "A2", "Z", "N"])
        with gzip.GzipFile(fileobj=content) as gz:
            header = next(line for line in gz if not line.startswith(b"##")).decode().split()
            for line in gz:
                counts["all_source_rows"] += 1
                if line.split(None, 1)[0] != chr_token:
                    continue
                counts["chromosome_rows"] += 1
                row = dict(zip(header, line.decode().split(), strict=True))
                if trait == "ADHD":
                    marker, pos, a1, a2 = (row[k] for k in ("SNP","BP","A1","A2"))
                    beta, info = math.log(float(row["OR"])), float(row["INFO"])
                    candidates = index.get((int(row["Nca"]), int(row["Nco"])), ())
                    if len(candidates) != 1:
                        counts["no_unique_cohort_neff"] += 1
                        continue
                    n = next(iter(candidates))
                else:
                    marker, pos, a1, a2 = (row[k] for k in ("ID","POS","ALT","REF"))
                    beta, info, n = float(row["BETA"]), float(row["IMPINFO"]), 2*float(row["NEFFDIV2"])
                if not marker.startswith("rs") or not marker[2:].isdigit():
                    counts["non_rs_identifier"] += 1
                    continue
                if len(a1) != 1 or len(a2) != 1 or a1 == a2 or set([a1, a2]) - set("ACGT"):
                    counts["non_biallelic_snv"] += 1
                    continue
                if {a1, a2} in ({"A","T"}, {"C","G"}):
                    counts["strand_ambiguous"] += 1
                    continue
                if info <= 0.6:
                    counts["info_at_most_0_6"] += 1
                    continue
                if n <= .5*full_n:
                    counts["effective_size_at_most_half"] += 1
                    continue
                if trait == "ADHD":
                    case_n, control_n = int(row["Nca"]), int(row["Nco"])
                    frequency = (case_n*float(row["FRQ_A_38691"]) + control_n*float(row["FRQ_U_186843"]))/(case_n+control_n)
                    if not 0.01 < frequency < 0.99:
                        counts["minor_allele_frequency_at_most_0_01"] += 1
                        continue
                se = float(row["SE"])
                if not all(math.isfinite(x) for x in (n, info, beta, se)) or se <= 0 or n <= 0:
                    raise ValueError(f"Invalid analysis row for {marker}")
                if marker in seen:
                    raise ValueError(f"Duplicate retained marker {marker}")
                seen.add(marker)
                writer.writerow([marker, chromosome, int(pos), a1, a2, format(beta/se, ".17g"), format(n, ".17g")])
                counts["output_rows"] += 1
                sample_sizes[n] += 1
                largest = max(largest, n)
    if (content.size, content.md5.hexdigest()) != (source_bytes, source_md5):
        raise ValueError("Downloaded compressed bytes failed full validation.")
    path = args.out/"trait.sumstats"
    receipt = dict(trait=trait, chromosome=chromosome, figshare_article=article, version=1, source_name=file["name"],
                   source_url=url(fid), source_bytes=source_bytes, source_md5=source_md5,
                   full_source_sha256=content.sha.hexdigest(), effect_allele=("A1" if trait=="ADHD" else "ALT"),
                   z_source=("log(OR)/SE" if trait=="ADHD" else "BETA/SE"), effective_sample_size=(
                      "Sum 4*ncase*ncontrol/(ncase+ncontrol) within contributing cohorts, using a unique reconstruction from both source per-SNP counts and the 13 cohort metadata rows."
                      if trait=="ADHD" else "Twice the source NEFFDIV2 field."),
                   counts=dict(counts), effective_sample_size_threshold=.5*full_n, effective_sample_size_max=largest,
                   effective_sample_size_distinct=len(sample_sizes), effective_sample_size_min=min(sample_sizes),
                   output_sha256=hashlib.sha256(path.read_bytes()).hexdigest(), output_bytes=path.stat().st_size,
                   terms="Primary PGC research-use download. No cross-posting of summary-statistic rows.")
    if trait == "ADHD":
        receipt["cohort_metadata"] = dict(url=url(COHORTS[0]), md5=COHORTS[1],cohorts=13,cases=38691,controls=186843)
    (args.out/"receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")


if __name__ == "__main__":
    main()
