"""Recompute the public P184 1KGP pairwise FST analysis with stock VCFtools 0.1.16.

Requires Linux, h5py and NumPy. The input is the public 1KGP_dataset.hdf5 from
Zenodo record 16943452. The acquired biobank validation cohorts are unnecessary.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import shutil
import subprocess
import time

import h5py
import numpy as np


def sha256(path):
    with path.open("rb") as stream:
        value = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def read_cohort(path):
    with h5py.File(path) as source:
        genotypes = source["inputs"][:]
        samples = source["samples"].asstr()[:]
        variants = source["snp_names"].asstr()[:]
        classes = source["class_label_names"].asstr()[:]
        labels = classes[source["class_labels"][:]]
    if genotypes.shape != (2322, 229986) or len(set(samples)) != 2322 or len(set(variants)) != 229986:
        raise ValueError("Unexpected P184 genotype axes")
    if genotypes.min() != 0 or genotypes.max() != 2 or len(set(classes)) != 24:
        raise ValueError("Expected complete biallelic diploid genotypes in 24 populations")
    groups = {name: np.flatnonzero(labels == name) for name in classes}
    columns = []
    for var in variants:
        chrom, pos, ref, suffix = var.split(":")
        alt, counted = suffix.split("_")
        if int(pos) < 1 or len(ref) != 1 or len(alt) != 1 or ref == alt or counted not in (ref, alt):
            raise ValueError("Unrecognized biallelic marker name")
        columns.append((chrom, pos, ref, alt, counted))
    flip = np.array([counted == ref for _, _, ref, _, counted in columns])
    # Dosages count the marker-name suffix allele. A simultaneous per-site reversal
    # in both populations leaves Weir-Cockerham FST invariant.
    genotypes[:, flip] = 2 - genotypes[:, flip]
    prefixes = [f"{c}\t{p}\t{n}\t{r}\t{a}\t.\tPASS\t.\tGT".encode()
                for n, (c, p, r, a, _) in zip(variants, columns)]
    coordinates = [(c,p) for c,p,_,_,_ in columns]
    frequencies, heterozygosity = {}, {}
    for name, idx in groups.items():
        g = genotypes[idx, :]
        frequencies[name] = g.sum(axis=0) / (2 * len(idx))
        heterozygosity[name] = np.count_nonzero(g == 1, axis=0) / len(idx)
    return genotypes, samples, groups, prefixes, coordinates, frequencies, heterozygosity, int(flip.sum())


def independent(n1, n2, p1, p2, h1, h2):
    """Diploid, biallelic Weir-Cockerham (1984) variance components for two populations."""
    total = n1 + n2
    nbar = total / 2
    nc = total - (n1*n1 + n2*n2)/total
    pbar = (n1*p1 + n2*p2) / total
    hbar = (n1*h1 + n2*h2) / total
    s2 = (n1*(p1-pbar)**2 + n2*(p2-pbar)**2) / nbar
    a = nbar/nc * (s2 - (pbar*(1-pbar) - s2/2 - hbar/4) / (nbar-1))
    b = nbar/(nbar-1) * (pbar*(1-pbar) - s2/2 - (2*nbar-1)/(4*nbar)*hbar)
    c = hbar/2
    denom = a+b+c
    fst = np.full_like(a, np.nan)
    np.divide(a, denom, out=fst, where=denom != 0)
    return fst, a, denom


def dump_vcf(stream, genotypes, samples, indices, prefixes):
    fixed = b"##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
    stream.write(fixed + b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                 b"\t".join(s.encode() for s in samples[indices]) + b"\n")
    codes = np.array([b"\t0/0", b"\t0/1", b"\t1/1"], dtype="S4")
    for start in range(0, len(prefixes), 2048):
        stop = min(len(prefixes), start+2048)
        block = np.ascontiguousarray(codes[genotypes[indices, start:stop].T])
        lines = block.view(f"S{4 * len(indices)}").ravel()
        stream.write(b"".join(prefixes[start+i] + row.tobytes() + b"\n" for i, row in enumerate(lines)))


def run_pair(pair, args, cohort):
    genotypes, samples, groups, prefixes, coordinates, frequencies, h, _ = cohort
    left, right = pair
    name = left + "_" + right
    folder = args.out / name
    final = folder / "result.json"
    if final.exists():
        result = json.loads(final.read_bytes())
        if result["inputs"] != args.input_hashes or result["pair"] != list(pair):
            raise ValueError("Existing fit provenance differs")
        if sha256(folder/"per-site.weir.fst.gz") != result["compressed_output_sha256"]:
            raise ValueError("Existing stock output bytes differ")
        return result
    folder.mkdir(exist_ok=False)
    for group in pair:
        (folder/(group+".pop")).write_text("\n".join(samples[groups[group]])+"\n")
    command = [str(args.binary), "--vcf", "-", "--weir-fst-pop", left+".pop",
               "--weir-fst-pop", right+".pop", "--out", "per-site"]
    start = time.monotonic()
    with (folder/"runtime.log").open("xb") as log:
        with subprocess.Popen(command, cwd=folder, stdin=subprocess.PIPE, stdout=log, stderr=subprocess.STDOUT) as child:
            try:
                dump_vcf(child.stdin, genotypes, samples, np.sort(np.concatenate([groups[left], groups[right]])), prefixes)
            finally:
                child.stdin.close()
            if child.wait() != 0:
                raise RuntimeError("VCFtools failed: "+name)
    fst, a, denom = independent(len(groups[left]), len(groups[right]), frequencies[left], frequencies[right], h[left], h[right])
    data = folder/"per-site.weir.fst"
    values = np.empty(len(fst))
    with data.open() as stream:
        if stream.readline().split() != ["CHROM", "POS", "WEIR_AND_COCKERHAM_FST"]:
            raise ValueError("Unexpected VCFtools output header")
        idx = 0
        for line in stream:
            chrom, pos, value = line.rstrip("\n").split("\t")
            if idx >= len(fst) or coordinates[idx] != (chrom,pos):
                raise ValueError("VCFtools changed the input site roster/order")
            values[idx] = float(value)
            idx += 1
        if idx != len(fst):
            raise ValueError("VCFtools omitted input sites")
    valid = np.isfinite(fst)
    if not np.array_equal(valid, np.isfinite(values)):
        raise ValueError("Independent estimator disagrees on undefined sites")
    delta = np.abs(values[valid] - fst[valid])
    if delta.max() > 5.1e-7:
        raise ValueError(f"Independent estimator disagrees on {name}: max {delta.max()}")
    compressed = folder/"per-site.weir.fst.gz"
    with data.open("rb") as stream, gzip.open(compressed, "xb", compresslevel=1) as dest:
        shutil.copyfileobj(stream,dest)
    raw_sha = sha256(data)
    with gzip.open(compressed, "rb") as stream:
        digest = hashlib.sha256()
        for buf in iter(lambda: stream.read(1024*1024), b""):
            digest.update(buf)
    if digest.hexdigest() != raw_sha:
        raise ValueError("Per-site compressed output failed complete readback")
    data.unlink()
    result = {"pair": list(pair), "n_left": len(groups[left]), "n_right": len(groups[right]), "sites": len(fst),
              "finite_sites": int(valid.sum()), "negative_finite_sites": int((values[valid]<0).sum()),
              "mean_fst": float(values[valid].mean()), "mean_nonnegative_fst": float(np.maximum(values[valid],0).mean()),
              "weighted_fst": float(a[valid].sum()/denom[valid].sum()),
              "independent_mean_fst": float(fst[valid].mean()), "maximum_per_site_absolute_error": float(delta.max()),
              "raw_output_sha256": raw_sha, "compressed_output_sha256": sha256(compressed),
              "inputs": args.input_hashes, "elapsed_seconds":time.monotonic()-start}
    final.write_text(json.dumps(result,indent=2)+"\n")
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--binary", type=Path, required=True)
    p.add_argument("--binary-sha256", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--pair", help="One explicitly selected pair, as LEFT,RIGHT")
    args=p.parse_args()
    args.binary=args.binary.resolve(strict=True)
    if sha256(args.binary) != args.binary_sha256:
        raise ValueError("The original runtime digest differs")
    args.input_hashes={"binary_sha256":args.binary_sha256,"hdf5_sha256":sha256(args.input)}
    cohort=read_cohort(args.input)
    groups=cohort[2]
    pairs=[tuple(args.pair.split(","))] if args.pair else list(combinations(sorted(groups),2))
    if args.workers < 1 or any(a not in groups or b not in groups or a >= b for a,b in pairs):
        raise ValueError("Invalid population pair or worker count")
    args.out.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        for result in executor.map(lambda pair: run_pair(pair,args,cohort), pairs):
            print(" ".join(result["pair"]), result["mean_fst"], result["elapsed_seconds"], flush=True)
    if not args.pair:
        report={"study":"P184","total_cells":2322,"input_variants":229986,"pairs":len(pairs),
                "genotype_codes":[0,1,2],"reference_allele_coded_sites":cohort[-1],
                "population_counts":{key:len(idx) for key,idx in groups.items()},
                "input_hashes":args.input_hashes}
        (args.out/"complete.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    main()
