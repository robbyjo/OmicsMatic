"""Check packaged RareEffect against public paper tables and independently prepared genotype matrices."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import zipfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def archive_rows(path, series):
    with zipfile.ZipFile(path) as z:
        for group in ("binary", "continuous"):
            with z.open(f"RareEffect_{series}_{group}.txt") as f:
                yield from ((group, row) for row in csv.DictReader(io.TextIOWrapper(f), delimiter="\t"))


def run(jar, out, *options):
    subprocess.run(["java", "-Xmx1g", "-jar", str(jar), "rareeffect", *map(str, options),
                    "--out", str(out), "--no-config"], check=True)


def verify_summary(args):
    h2 = args.study / "RareEffect_h2.zip"
    effects = args.study / "RareEffect_effect_size.zip"
    out = args.out / "summary"
    run(args.jar, out, "summary", "--h2", h2, "--effects", effects)
    counts = {}
    signed = {}
    for group, rec in archive_rows(h2, "h2"):
        key = (group, rec["pheno"], rec["gene"])
        assert key not in counts
        counts[key] = [set(), 0, 0, 0]
        signed[key] = [float(rec[c]) for c in ("LoF", "mis", "syn", "signed_h2")]
    for group, rec in archive_rows(effects, "variant_effect"):
        stats = counts[(group, rec["pheno"], rec["gene"])]
        assert rec["variant"] not in stats[0]
        stats[0].add(rec["variant"])
        beta = float(rec["beta"])
        assert math.isfinite(beta) and float(rec["PEV"]) >= 0
        stats[1 if beta > 0 else 2 if beta < 0 else 3] += 1
    joined = read(out / "genes.tsv")
    assert len(joined) == len(counts) == 3034
    gap = 0
    for row in joined:
        key = tuple(row[k] for k in ("trait_type", "pheno", "gene"))
        markers, *signs = counts[key]
        assert [int(row[k]) for k in ("positive_beta", "negative_beta", "zero_beta")] == signs
        assert len(markers) == int(row["unique_markers"]) == int(row["effect_rows"])
        assert all((k in markers) == (row[k] == "true") for k in ("lof_UR","mis_UR","syn_UR"))
        expected = signed[key]
        assert expected == [float(row[k]) for k in ("LoF","mis","syn","signed_h2")]
        difference = abs(expected[-1]) - sum(expected[:3])
        assert math.isclose(difference,float(row["abs_h2_minus_component_sum"]),abs_tol=1e-15)
        gap = max(gap,abs(difference))
    assert gap < 1e-10
    traits = read(out / "traits.tsv")
    numbers = {}
    for kind, n, ng, nv in (("binary",39,390,42248), ("continuous",61,2644,365130)):
        matches = [r for r in traits if r["trait_type"] == kind]
        assert [len(matches),sum(int(r["gene_records"]) for r in matches),sum(int(r["effect_rows"]) for r in matches)] == [n,ng,nv]
        numbers[kind] = dict(traits=n,trait_gene_rows=ng,effects=nv)
    return dict(source="https://doi.org/10.5281/zenodo.20935280",sha256={p.name:sha(p) for p in (h2,effects)},
                full_row_checks=len(joined),strata=numbers,max_component_discrepancy=gap,
                exact_zero_betas=sum(stats[3] for stats in counts.values()),
                table_sha256={p.name:sha(p) for p in (out/"traits.tsv",out/"genes.tsv")})

def verify_matrices(args):
    checks = []
    for name, n in (("expression",445), ("binary",2504)):
        source = args.fit / name
        for threshold in (3,10):
            dest = args.out / f"{name}-mac{threshold}"
            run(args.jar,dest,"prepare","--bfile",source/"locus","--groups",source/"LDLR.group",
                "--gene","LDLR","--mac-threshold",threshold)
            baseline = source / f"mac{threshold}"
            matrix = read(dest/"genotypes.tsv")
            reference = read(baseline/"genotypes.tsv")
            assert len(matrix) == len(reference) == n
            assert list(matrix[0]) == list(reference[0])
            for left,right in zip(matrix,reference,strict=True):
                assert left["sample_id"] == right["sample_id"]
                assert all(float(left[id]) == float(right[id]) for id in left if id != "sample_id")
            variants = read(dest/"variants.tsv")
            expected = read(baseline/"variants.tsv")
            assert len(variants) == len(expected)
            assert all(all(v[k] == e[k] for k in ("variant","annotation","flipped")) for v,e in zip(variants,expected,strict=True))
            checks.append(dict(cohort=name,samples=n,mac_threshold=threshold,columns=len(variants),
                               sample_dosages_compared=n*len(variants),source_matrix_sha256=sha(baseline/"genotypes.tsv"),
                               prepared_sha256=sha(dest/"genotypes.tsv")))
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","fit","study","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    report = dict(jar_sha256=sha(args.jar),summary=verify_summary(args),prepared=verify_matrices(args))
    (args.out/"NATIVE-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")
