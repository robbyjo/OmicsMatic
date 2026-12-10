"""Prepare a private BGEN encoding benchmark from measured 1000 Genomes calls and GENCODE 38."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd
import zarr

GTF = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz"
GTF_SHA = "22020df0d3356e965868f4b193e89fa13e838b950a574349f7fcd461ac01c050"
BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
GENES = ["APOC3", "LDLR", "PCSK9", "LPL", "ANGPTL3", "TTR", "MC4R", "HBB"]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def gtf_features(path, out):
    if digest(path.read_bytes()) != GTF_SHA:
        raise ValueError("GENCODE v38 release checksum mismatch")
    records, exons, rows = {}, {g: [] for g in GENES}, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                rows.append(line)
                continue
            chrom, source, tag, start, end, _, _, _, attributes = line.rstrip().split("\t")
            if source != "HAVANA" or tag not in ("gene", "exon"):
                continue
            a = dict(re.findall(r'([a-zA-Z_]+) "([^"]+)"', attributes))
            name = a.get("gene_name")
            if name not in GENES or a.get("gene_type") != "protein_coding":
                continue
            rows.append(line)
            if tag == "gene":
                if name in records:
                    raise ValueError(f"Duplicate gene {name}")
                records[name] = (a["gene_id"], chrom, int(start) - 1, int(end))
            else:
                exons[name].append((int(start) - 300, int(end) + 300))
    assert set(records) == set(GENES) and all(exons.values())
    (out / "genes.gtf").write_text("".join(rows))
    return records, exons


def records_for_gene(gene, ref, exons, root):
    ensembl, chrom, start, end = ref
    url = BASE + f"1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    region = f"{chrom}:{start + 1 - 300}-{end + 300}"
    job = root / gene
    job.mkdir()
    raw = subprocess.check_output(["tabix", "-h", url, region], cwd=job)
    lines = raw.decode().splitlines()
    header = next(line for line in lines if line.startswith("#CHROM"))
    samples = header.split("\t")[9:]
    assert len(samples) == 3202 and len(set(samples)) == 3202
    index, = job.glob("*.tbi")
    with urlopen(Request(url, headers={"Range":"bytes=0-0"}), timeout=60) as r:
        if r.status != 206:
            raise ValueError("Expected ranged VCF response")
        etag, size = r.headers["ETag"], int(r.headers["Content-Range"].split("/")[-1])
    dosage = np.zeros(len(samples))
    rare_count = np.zeros(len(samples), dtype=int)
    seen, variant_rows = set(), []
    reasons = Counter()
    weight_sum = 0.0
    for line in lines:
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        pos, rsid, a, b = int(fields[1]), fields[2], fields[3], fields[4]
        reasons["raw_region_records"] += 1
        if fields[6] not in {"PASS", "."} or len(a) != 1 or len(b) != 1 or a not in "ACGT" or b not in "ACGT" or a == b:
            continue
        if not any(lo <= pos <= hi for lo, hi in exons):
            continue
        reasons["released_biallelic_snv_within_exon_margin"] += 1
        gt_index = fields[8].split(":").index("GT")
        gt = [x.split(":")[gt_index] for x in fields[9:]]
        if any(len(g) != 3 or g[0] not in "01" or g[2] not in "01" or g[1] not in "|/" for g in gt):
            reasons["incomplete_genotypes_excluded"] += 1
            continue
        allele_counts = np.fromiter((int(g[0]) + int(g[2]) for g in gt), dtype=np.int8)
        ac = int(allele_counts.sum())
        af = ac / (2 * len(samples))
        info = dict(field.split("=", 1) for field in fields[7].split(";") if "=" in field)
        if int(info["AC"]) != ac or int(info["AN"]) != 2 * len(samples):
            raise ValueError(f"Released AC/AN differs from genotype counts at {chrom}:{pos}")
        if not 0 < af < .001:
            continue
        key = (chrom, pos, a, b)
        if key in seen:
            raise ValueError(f"Duplicate allele {key}")
        seen.add(key)
        # Density of Beta(1,25). The common factor 25 cancels in normalization.
        weight = (1.0 - af) ** 24
        dosage += weight * allele_counts
        rare_count += allele_counts
        weight_sum += weight
        variant_rows.append([gene, ensembl, chrom, pos, rsid, a, b, ac, 2 * len(samples)])
    if not variant_rows:
        raise ValueError(f"No eligible variants in {gene}")
    score = np.stack((dosage / (2 * weight_sum), rare_count / (2 * len(seen))), axis=1)
    assert np.isfinite(score).all() and np.all((score >= 0) & (score <= 1))
    report = dict(ensembl=ensembl, region=region, source=url, etag=etag, remote_bytes=size,
                  query="tabix -h URL REGION", selected_vcf_sha256=digest(raw),
                  tbi_sha256=digest(index.read_bytes()), tbi_bytes=index.stat().st_size,
                  filters=dict(reasons), retained_sites=len(seen), alt_copies=int(rare_count.sum()),
                  carriers=int(sum(rare_count > 0)), max_alt_copies=int(rare_count.max()),
                  pseudovariant_position=end-start)
    return samples, score, variant_rows, report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gtf", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    public = a.out / "references"
    public.mkdir()
    indexing = a.out / "query"
    indexing.mkdir()
    refs, exons = gtf_features(a.gtf, public)
    with ThreadPoolExecutor(3) as pool:
        results = list(pool.map(lambda g: records_for_gene(g, refs[g], exons[g], indexing), GENES))
    ids = results[0][0]
    assert all(res[0] == ids for res in results)
    burdens = np.stack([res[1] for res in results], axis=1)
    native_ids = [907,215,101,811,92,37,489,18]
    metadata = [(i,*refs[g]) for i,g in zip(native_ids,GENES)]
    header = ["gene_id","ensembl_id","chromosome","start","end"]
    pd.DataFrame(metadata,columns=header).to_csv(a.out / "genes.tsv",sep="\t",index=False)
    pd.DataFrame({"id":native_ids,"gene":[refs[g][0] for g in GENES]}).to_parquet(a.out / "gene-metadata.parquet")
    np.save(a.out / "genes.npy",np.array(native_ids,dtype=int))
    zarr.save(str(a.out / "sample_ids.zarr"),np.array(ids,dtype=str))
    zarr.save(str(a.out / "burdens.zarr"),burdens)
    # A deliberately distinct ordering for source phenotype-side companion validation.
    xy = a.out / "xy"
    xy.mkdir()
    zarr.save(str(xy / "sample_ids.zarr"),np.array(ids[::-1],dtype=str))
    zarr.save(str(xy / "x.zarr"),np.zeros((len(ids),1)))
    zarr.save(str(xy / "y.zarr"),np.zeros((len(ids),1)))
    for label,score in [("beta25",burdens[:,:,0]),("unweighted",burdens[:,:,1]),("average",burdens.mean(axis=2))]:
        df = pd.DataFrame(score,columns=native_ids)
        df.insert(0,"sample_id",ids)
        df.to_csv(a.out / f"scores-{label}.tsv",sep="\t",index=False,float_format="%.17g")
    with (public / "rare-sites.tsv").open("w",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["gene","ensembl","chrom","pos","id","ref","alt","ac","an"])
        for _,_,rows,_ in results: w.writerows(rows)
    out = dict(scope="Independent measured rare-variant formatting control",samples=len(ids),genes=len(GENES),
               repeats=["normalized Beta(1,25)-weighted ALT counts", "normalized unweighted ALT counts"],
               ascertainment="Complete diploid biallelic SNVs in the filtered release (FILTER PASS or the release’s unspecified .) within 300 bp of a GENCODE v38 HAVANA protein-coding gene exon; 0 < cohort ALT frequency < 0.001",
               sample_order_sha256=digest(("\n".join(ids)+"\n").encode()),gtf_source=GTF,gtf_sha256=GTF_SHA,
               genes_in_file_order=GENES,source_by_gene={g:r[3] for g,r in zip(GENES,results)},
               no_uk_biobank_data=True)
    (public / "source.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__ == "__main__":
    main()
