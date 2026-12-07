"""Prepare a prespecified external frontal-cortex check at four P104 lead-variant windows."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import NormalDist
import subprocess

import requests

BASE = "https://1000genomes.s3.amazonaws.com/release/20130502/"
PANEL = BASE + "integrated_call_samples_v3.20130502.ALL.panel"
API = "https://gtexportal.org/api/v2/association/dyneqtl"
TISSUE = "Brain_Frontal_Cortex_BA9"
LOCI = {
    "EGFR": ("ENSG00000146648.17", "7", 54881563, "rs74504435"),
    "NGEF": ("ENSG00000066248.14", "2", 232926898, "rs1878289"),
    "RERE": ("ENSG00000142599.17", "1", 8387662, "rs2120461"),
    "SUPT3H": ("ENSG00000196284.15", "6", 45439917, "rs2677109"),
}


def compressed(path, content):
    if not path.exists():
        with path.open("xb") as dest:
            dest.write(gzip.compress(content, compresslevel=6, mtime=0))


def get_panel(path):
    if not path.exists():
        r = requests.get(PANEL, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    rows = list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))
    pool = {r["sample"] for r in rows if r["super_pop"] == "EUR"}
    if len(rows) != 2504 or len(pool) != 503:
        raise ValueError("Unexpected phase 3 European reference size")
    return pool


def get_variants(folder, chromosome, coord, reference_panel):
    vcf = f"ALL.chr{chromosome}.phase3_shapeit2_mvncall_integrated_v3plus_nounphased.rsID.genotypes.GRCh38_dbSNP_no_SVs.vcf.gz"
    url = BASE + "supporting/GRCh38_positions/" + vcf
    region = f"{chromosome}:{coord-2000}-{coord+2000}"
    path = folder / "1000G.region.vcf.gz"
    if not path.exists():
        cmd = ["tabix", "-h", url, region]
        compressed(path, subprocess.check_output(cmd, cwd=folder, timeout=240))
    exclusions = Counter()
    candidate = []
    for line in gzip.decompress(path.read_bytes()).decode().splitlines():
        if line.startswith("##"):
            continue
        fields = line.split("\t")
        if fields[0] == "#CHROM":
            columns = [i for i, sample in enumerate(fields) if i >= 9 and sample in reference_panel]
            if len(columns) != 503:
                raise ValueError("Reference donors missing from VCF")
            continue
        chrom, pos, snp, ref, alt = fields[:5]
        if chrom != chromosome or not coord-2000 <= int(pos) <= coord+2000:
            raise ValueError("Variant outside declared region")
        if not (len(ref) == len(alt) == 1 and ref in "ACGT" and alt in "ACGT" and snp.startswith("rs")):
            exclusions["non_biallelic_SNV_or_no_rsid"] += 1
            continue
        gi = fields[8].split(":").index("GT")
        gt = [fields[i].split(":")[gi].replace("|", "/") for i in columns]
        if any(t not in {"0/0", "0/1", "1/0", "1/1"} for t in gt):
            exclusions["incomplete_reference_dosage"] += 1
            continue
        doses = [t.count("1") for t in gt]
        af = sum(doses) / (2 * len(doses))
        if min(af, 1-af) < 0.05:
            exclusions["reference_MAF_below_0.05"] += 1
            continue
        key = f"chr{chrom}_{pos}_{ref}_{alt}_b38"
        candidate.append((key, snp, doses))
    if len({v[0] for v in candidate}) != len(candidate):
        raise ValueError("Duplicated reference allele identifier")
    return candidate, exclusions, url, region


def effects(folder, gene, variants):
    path = folder / "GTEx.aggregate.json"
    if path.exists():
        return json.loads(path.read_bytes())
    rows = []
    errors = []
    for offset in range(0, len(variants), 12):
        batch = [{"gencodeId": gene, "variantId": v[0], "tissueSiteDetailId": TISSUE} for v in variants[offset:offset+12]]
        r = requests.post(API, params={"datasetId": "gtex_v8"}, json=batch, timeout=120)
        r.raise_for_status()
        data = r.json()
        for rec in data["data"]:
            if rec["gencodeId"] != gene or rec["datasetId"] != "gtex_v8" or rec["tissueSiteDetailId"] != TISSUE:
                raise ValueError("Unexpected GTEx dataset or gene")
            rows.append({k: rec[k] for k in ["variantId","gencodeId","tissueSiteDetailId","datasetId","nes","error","pValue","tStatistic"]})
        for err in data["errors"]:
            errors.append({k:err[k] for k in ("variantId","snpId","message","error") if k in err})
    obj = {"associations":rows, "api_errors":errors}
    path.write_text(json.dumps(obj, indent=2) + "\n")
    return obj


def make_set(folder, symbol, reference_panel):
    gene, chrom, coordinate, lead = LOCI[symbol]
    folder.mkdir(exist_ok=True, parents=True)
    candidates, skipped, url, region = get_variants(folder, chrom, coordinate, reference_panel)
    calls = effects(folder, gene, candidates)
    recorded = {r["variantId"]:r for r in calls["associations"]}
    if len(recorded) != len(calls["associations"]) or not recorded.keys() <= {x[0] for x in candidates}:
        raise ValueError("Unexpected matched GTEx variants")
    used = []
    for key, rs, vector in candidates:
        rec = recorded.get(key)
        if rec is None or rec["pValue"] is None:
            skipped["unavailable_GTEx_association"] += 1
            continue
        p, t = rec["pValue"], rec["tStatistic"]
        if not 0 < p <= 1 or not math.isclose(rec["nes"]/rec["error"], t, rel_tol=1e-6):
            raise ValueError("Inconsistent marginal slope, SE, t or P")
        z = -math.copysign(1, t) * NormalDist().inv_cdf(p/2)
        if z == 0:
            skipped["zero_Z"] += 1
            continue
        mean = sum(vector) / len(vector)
        scale = math.sqrt(sum((x-mean)**2 for x in vector))
        used.append((key, rs, z, [(x-mean)/scale for x in vector]))
    if len(used) < 2:
        raise ValueError(f"{symbol} has insufficient matched variants")
    with (folder / "ld.tsv").open("w") as ld, (folder / "z.tsv").open("w") as zz:
        for i, (key, _, z, v) in enumerate(used):
            zz.write(f"{key}\t{z:.17g}\n")
            ld.write("\t".join("1" if i == j else format(sum(x*y for x,y in zip(v,w)), ".17g") for j, (_,_,_,w) in enumerate(used))+"\n")
    anchor = next((v for v in candidates if v[1]==lead and int(v[0].split("_")[1])==coordinate), None)
    n = None
    if anchor is not None and anchor[0] in recorded:
        proof = folder / "GTEx.anchor.json"
        if not proof.exists():
            query = dict(datasetId="gtex_v8", tissueSiteDetailId=TISSUE, gencodeId=gene, variantId=anchor[0])
            single = requests.get(API, params=query, timeout=45)
            single.raise_for_status()
            rec = single.json()
            public = {k:rec[k] for k in ["variantId","gencodeId","pValue","tStatistic","homoRefCount","homoAltCount","hetCount"]}
            proof.write_text(json.dumps(public,indent=2)+"\n")
        measured = json.loads(proof.read_bytes())
        n=sum(measured[k] for k in ["homoRefCount","homoAltCount","hetCount"])
        assert measured["variantId"]==anchor[0] and measured["gencodeId"]==gene
        assert math.isclose(measured["tStatistic"],recorded[anchor[0]]["tStatistic"],rel_tol=1e-6)
    return dict(gene=symbol, gene_id=gene, region=region, published_lead=lead, reference_url=url, GTEx_lead_observations=n,
        matched_variants=len(used), reference_candidates=len(candidates), maximum_absolute_z=max(abs(v[2]) for v in used),
        lead_signed_z=next((v[2] for v in used if v[1]==lead),None), exclusions=dict(skipped), api_errors=len(calls["api_errors"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    panel = get_panel(args.panel)
    results = [make_set(args.out/symbol, symbol, panel) for symbol in LOCI]
    (args.out/"input-audit.json").write_text(json.dumps(dict(status="PASS", study="Independent GTEx v8 bulk frontal cortex",
        reference="1000 Genomes Phase 3, 503 EUR donors, GRCh38 and ALT-coded dosages", loci=results),indent=2)+"\n")
