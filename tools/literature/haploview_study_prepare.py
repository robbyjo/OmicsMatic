"""Prepare private founder PED/HAPS and phased VCF panels from the published GRCh38 intervals."""
import argparse
import csv
import gzip
import json
import subprocess
from pathlib import Path

FOCAL = "rs10494217"
PAIR = ("rs2335521", "rs4134826")
REGIONS = {"P192": ("1", "118916565-118942565"), "P193": ("19", "7623728-7627190")}
SUPPLEMENT = ("rs62113423", "rs62113424", "rs62113429", "rs4134851", "rs4134849",
              "rs2335521", "rs4134842", "rs4134838", "rs4134826")
BASE = "https://1000genomes.s3.amazonaws.com/release/20130502/"


def retrieve(ref):
    import urllib.request
    ref.mkdir(parents=True, exist_ok=True)
    roster = ref / "population.panel"
    if not roster.exists():
        urllib.request.urlretrieve(BASE + "integrated_call_samples_v3.20130502.ALL.panel", roster)
    for paper, (chrom, region) in REGIONS.items():
        name = ("ALL.chr" + chrom + ".phase3_shapeit2_mvncall_integrated_v3plus_nounphased."
                "rsID.genotypes.GRCh38_dbSNP_no_SVs.vcf.gz")
        url = BASE + "supporting/GRCh38_positions/" + name
        index = ref / (name + ".tbi")
        if not index.exists():
            urllib.request.urlretrieve(url + ".tbi", index)
        subset = ref / (paper + "-rsid.vcf.gz")
        if not subset.exists():
            subprocess.run(["bcftools", "view", "--no-version", "-r", chrom + ":" + region,
                            "-Oz", "-o", str(subset), url + "##idx##" + str(index)], check=True)


def read_vcf(path):
    with gzip.open(path, "rt") as handle:
        header = next(line for line in handle if line.startswith("#CHROM")).split()
        records = [line.split() for line in handle]
    if any(row[8] != "GT" or not set(row[9:]) <= {"0|0", "0|1", "1|0", "1|1"} for row in records if "," not in row[4]):
        raise ValueError("Expected complete diploid phased calls in the pinned release")
    return header[9:], records


def common(row, group):
    alt = sum(row[9 + i].count("1") for i in group)
    return 20 * min(alt, 2 * len(group) - alt) > 2 * len(group)


def output_panel(folder, header, records, indices, focal):
    folder.mkdir(parents=True, exist_ok=False)
    names = [header[i] for i in indices]
    ids = [r[2] for r in records]
    if len(set(ids)) != len(ids) or any(r[3] not in "ACGT" or r[4] not in "ACGT" for r in records):
        raise ValueError("Marker or allele ambiguity")
    (folder / "markers.info").write_text("".join(f"{r[2]}\t{r[1]}\n" for r in records))
    (folder / "markers.map").write_text("".join(f"{r[0]}\t{r[2]}\t0\t{r[1]}\n" for r in records))
    (folder / "samples.txt").write_text("\n".join(names) + "\n")
    with (folder / "panel.vcf").open("w") as out:
        print("##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names),
              sep="\n", file=out)
        for r in records:
            print(*r[:5], ".", "PASS", ".", "GT", *(r[9+i] for i in indices), sep="\t", file=out)
    with (folder / "panel.haps").open("w") as haps, (folder / "panel.ped").open("w") as ped:
        for i in indices:
            chromosomes = [[], []]
            for r in records:
                copies = r[9+i].split("|")
                for c in (0, 1):
                    chromosomes[c].append(str("ACGT".index(r[3+int(copies[c])]) + 1))
            for h in chromosomes:
                print(header[i], header[i], *h, file=haps)
            print(header[i], header[i], "0", "0", "0", "0",
                  *(a for pair in zip(*chromosomes) for a in pair), file=ped)
    fr = next(r for r in records if r[2] == focal)
    alt = sum(fr[9+i].count("1") for i in indices)
    return {"samples": len(names), "markers": len(records), "expected_pairs": len(ids)*(len(ids)-1)//2,
            "focal_alt_copies": alt, "focal_alt_frequency": alt/(2*len(names)),
            "focal_marker_index_1based": ids.index(focal)+1}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", type=Path)
    ap.add_argument("--retrieve", action="store_true")
    ap.add_argument("--supplement", action="store_true", help="Prepare the nine markers from the P193 Table S2 resistin row")
    args = ap.parse_args()
    if args.supplement:
        REGIONS.clear()
        REGIONS["P193-S2"] = ("19", "7614471-7627190")
    ref = args.stage / "reference"
    if args.retrieve:
        retrieve(ref)
    with (ref / "population.panel").open() as handle:
        roster = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
    result = {}
    for paper in REGIONS:
        names, rows = read_vcf(ref / (paper + "-rsid.vcf.gz"))
        if len(names) != 2504 or set(names) != set(roster):
            raise ValueError("Inconsistent Phase 3 roster")
        cohorts = {}
        sets = {}
        if paper == "P192":
            for basis in ("male", "all"):
                groups = {pop: [i for i, n in enumerate(names) if roster[n]["pop"] == pop
                                and (basis == "all" or roster[n]["gender"] == basis)] for pop in ("FIN", "GBR")}
                shared = [r for r in rows if r[3] in "ACGT" and r[4] in "ACGT" and len(r[3]) == len(r[4]) == 1
                          and all(common(r, members) for members in groups.values())]
                for pop, members in groups.items():
                    k = pop + "-" + basis
                    cohorts[k], sets[k] = members, shared
        else:
            for group in ("ALL", "AFR", "AMR", "EAS", "EUR", "SAS"):
                cohorts[group] = [i for i, n in enumerate(names) if group in ("ALL", roster[n]["super_pop"])]
                wanted = SUPPLEMENT if args.supplement else PAIR
                sets[group] = [r for r in rows if r[2] in wanted]
                assert tuple(r[2] for r in sets[group]) == wanted
        result[paper] = {"interval_records": len(rows), "groups": {}}
        for k in cohorts:
            result[paper]["groups"][k] = output_panel(args.stage / "study" / paper / k, names, sets[k],
                                                       cohorts[k], FOCAL if paper == "P192" else PAIR[0])
    name = "supplement-panel-summary.json" if args.supplement else "panel-summary.json"
    (args.stage / name).write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
