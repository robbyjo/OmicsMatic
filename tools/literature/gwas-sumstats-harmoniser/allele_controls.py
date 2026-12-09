"""Construct strand and effect-direction controls from published human MS genotype counts.

Run on Linux with antiword, bgzip and tabix. See ALLELES.md for source provenance.
The two studies here are independent technical controls for the catalogued P123 use.
"""
import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from statistics import NormalDist
from xml.etree import ElementTree


PAL = "rs11594656"
COHORTS = {"f99": (99, 1), "f98": (98, 2), "r98": (2, 98),
           "r99": (1, 99), "pal_only": (0, 0)}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
FIELDS = ("beta", "standard_error", "z_score", "odds_ratio", "ci_lower",
          "ci_upper", "effect_allele_frequency", "p_value")


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        table = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def genotype_counts(source, antiword):
    text = subprocess.check_output([antiword, "-w", "0", str(source / "genotypes.doc")]).decode("latin1")
    genotypes = defaultdict(list)
    marker = None
    for line in text.splitlines():
        header = re.match(r"^\s*(rs\d+)\s+\d+", line)
        if header:
            marker = header[1]
        row = re.match(r"^\s*([ATGC]{2})\s+(\d+)\s*\([^)]+\)\s+(\d+)\s*\(", line)
        if row:
            genotypes[marker].append((row[1], int(row[2]), int(row[3])))
    assert len(genotypes) == 8 and all(len(v) == 3 for v in genotypes.values())
    with (source / "madrid.tsv").open() as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            genotypes[PAL].append((r["genotype"], int(r["cases"]), int(r["controls"])))
    counts = {}
    for marker, rows in genotypes.items():
        cases, controls = Counter(), Counter()
        assert len(set(g for g, _, _ in rows)) == 3
        for genotype, ncases, ncontrols in rows:
            for base in genotype:
                cases[base] += ncases
                controls[base] += ncontrols
        assert set(cases) == set(controls) and len(cases) == 2
        counts[marker] = {a: (cases[a], controls[a]) for a in cases}
    assert counts[PAL] == {"T": (544, 746), "A": (284, 340)}
    return counts


def article_differences(source, counts):
    table = ElementTree.parse(source / "study.xml").find(".//table-wrap[@id='pone-0004137-t001']")
    comparisons = []
    for row in table.findall(".//tr"):
        cells = ["".join(c.itertext()).strip() for c in row]
        if len(cells) < 4 or cells[1] not in {"A", "C", "G", "T"}:
            continue
        label = re.match(r"rs\d+", cells[0])
        if label:
            marker = label[0]
        for i, group in enumerate(("cases", "controls")):
            n = int(re.match(r"\d+", cells[2+i])[0])
            derived = counts[marker][cells[1]][i]
            comparisons.append(dict(rsid=marker, allele=cells[1], group=group,
                                    table1=n, from_table_s2=derived, agrees=n == derived))
    assert len(comparisons) == 32 and sum(r["agrees"] for r in comparisons) == 9
    return comparisons


def markers(source, counts):
    placements = json.loads((source / "placements.json").read_text())
    placements[PAL] = json.loads((source / "palindromic.json").read_text())
    result = {}
    for marker, alleles in counts.items():
        mapping, = [m for m in placements[marker]["mappings"] if m["assembly_name"] == "GRCh38"
                    and m["strand"] == 1 and m["seq_region_name"] == "10"]
        reference, *alternates = mapping["allele_string"].split("/")
        # Only the pair actually genotyped by the study participates in the control.
        if reference not in alleles:
            alleles = {base.translate(COMPLEMENT): value for base, value in alleles.items()}
        other, = set(alleles) - {reference}
        assert reference in alleles and other in alternates
        result[marker] = (mapping["start"], reference, other, alleles)
    return result


def estimates(effect, other):
    a, b = effect
    c, d = other
    ratio = (a*d)/(b*c)
    beta = math.log(ratio)
    se = math.sqrt(sum(1/k for k in (a,b,c,d)))
    z = beta/se
    width = NormalDist().inv_cdf(0.975)*se
    return dict(zip(FIELDS, (beta, se, z, ratio, math.exp(beta-width), math.exp(beta+width),
                             (a+b)/(a+b+c+d), math.erfc(abs(z)/math.sqrt(2)))))


def prepare(source, dest, antiword):
    dest.mkdir()
    counts = genotype_counts(source, antiword)
    differences = article_differences(source, counts)
    sites = markers(source, counts)
    nonsymmetric = sorted(set(sites)-{PAL}, key=lambda k: sites[k][0])
    assert all(sites[k][1].translate(COMPLEMENT) != sites[k][2] for k in nonsymmetric)
    vcf = dest / "sites.vcf.gz"
    with vcf.open("wb") as out:
        lines = ["##fileformat=VCFv4.2", "##reference=GRCh38", "##contig=<ID=10,length=133797422>",
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
        for k in sorted(sites, key=lambda k: sites[k][0]):
            pos, ref, alt, _ = sites[k]
            lines.append(f"10\t{pos}\t{k}\t{ref}\t{alt}\t.\tPASS\t.")
        subprocess.run(["bgzip", "-c"], input=("\n".join(lines)+"\n").encode(), stdout=out, check=True)
    subprocess.run(["tabix", "-p", "vcf", str(vcf)], check=True)
    for name, (forward, reverse) in COHORTS.items():
        work = dest/name
        work.mkdir()
        submitted, expected = [], []
        mode = "forward" if forward == 99 else "reverse" if reverse == 99 else "drop"
        for i in range(forward+reverse+2):
            pal = i >= forward+reverse
            marker = PAL if pal else nonsymmetric[i % len(nonsymmetric)]
            pos, ref, alt, alleles = sites[marker]
            strand_reverse = (mode == "reverse") if pal else i >= forward
            swap = (i%2 == 1) if pal else (i//len(nonsymmetric)+i) % 2 == 1
            effect, other = (ref, alt) if swap else (alt, ref)
            submitted_effect = estimates(alleles[effect], alleles[other])
            canonical_effect = estimates(alleles[alt], alleles[ref])
            code = 9 if pal and mode == "drop" else (5 if pal else 10) + 2*strand_reverse + swap
            if strand_reverse:
                effect, other = effect.translate(COMPLEMENT), other.translate(COMPLEMENT)
            label = f"{name}.{i:03d}"
            submitted.append(dict(chromosome="10", base_pair_location=pos, effect_allele=effect,
                                  other_allele=other, **submitted_effect, rsid=marker, control_id=label))
            expected.append(dict(control_id=label, chromosome="10", base_pair_location=pos,
                                 effect_allele=alt, other_allele=ref, **canonical_effect, rsid=marker,
                                 hm_code=code))
        for filename, rows in (("input.tsv", submitted), ("expected.tsv", expected)):
            write_table(work/filename, sorted(rows, key=lambda r: (r["base_pair_location"],r["control_id"])))
    (dest/"table-comparisons.json").write_text(json.dumps(differences, indent=2)+"\n")


def sha256_file(path):
    with Path(path).open("rb") as src:
        digest = hashlib.sha256()
        for chunk in iter(lambda: src.read(1024*1024), b""):
            digest.update(chunk)
        return digest.hexdigest()


def compare(root, engine):
    profiles = {}
    for name in COHORTS:
        folder = root/name
        with (folder/"expected.tsv").open() as src:
            expected = {r["control_id"]: r for r in csv.DictReader(src, delimiter="\t")}
        product = folder/engine/"harmonised.tsv"
        with product.open() as src:
            observed = list(csv.DictReader(src, delimiter="\t"))
        codes = Counter()
        worst = defaultdict(float)
        seen = set()
        for obs in observed:
            key = obs["control_id"]
            assert key not in seen, (name,key,"duplicate")
            seen.add(key)
            exp = expected[key]
            assert obs["hm_code"] == exp["hm_code"], (engine,key,obs["hm_code"],exp["hm_code"])
            codes[obs["hm_code"]] += 1
            if exp["hm_code"] == "9":
                for field in ("effect_allele", "other_allele", "beta", "odds_ratio", "effect_allele_frequency"):
                    assert obs[field] == "#NA", (engine,key,field,obs[field])
                continue
            for field in ("chromosome","base_pair_location","effect_allele","other_allele","rsid"):
                assert obs[field] == exp[field], (engine,key,field,obs[field],exp[field])
            for field in FIELDS:
                value, target = float(obs[field]), float(exp[field])
                assert math.isclose(value, target, rel_tol=1e-12, abs_tol=1e-15), (engine,key,field,value,target)
                worst[field] = max(worst[field], abs(target-value))
        assert seen == set(expected), (name,"record coverage")
        forward, reverse = COHORTS[name]
        mode = "forward" if forward == 99 else "reverse" if reverse == 99 else "drop"
        vote_path = folder/engine/("counts.tsv" if engine == "native" else "full-counts.tsv")
        with vote_path.open() as stream:
            votes = dict(csv.reader(stream, delimiter="\t"))
        for label, target_count in (("Forward strand variant", forward), ("Reverse strand variant", reverse),
                                    ("Palindromic variant", 2), ("Invalid variant for harmonisation", 0),
                                    ("No VCF record found", 0)):
            assert int(votes[label]) == target_count, (name, engine, label, votes[label], target_count)
        assert votes["palin_mode"] == mode, (name, engine, "palin_mode", votes["palin_mode"], mode)
        if forward+reverse:
            assert math.isclose(float(votes["Full_ratio"]), forward/(forward+reverse))
        else:
            assert votes.get("Full_ratio", "#NA") == "#NA"
        profiles[name] = dict(encoding_controls=len(seen), expected_informative_votes=COHORTS[name],
                              consensus_mode=votes["palin_mode"], observed_code_counts=dict(sorted(codes.items())),
                              admitted=len(seen)-codes["9"], max_absolute_error=dict(worst),
                              output_sha256=sha256_file(product), vote_sha256=sha256_file(vote_path))
    return profiles


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    make = sub.add_parser("prepare")
    make.add_argument("source", type=Path)
    make.add_argument("destination", type=Path)
    make.add_argument("--antiword", default="antiword")
    check = sub.add_parser("compare")
    check.add_argument("destination", type=Path)
    check.add_argument("--engines", nargs="+", required=True)
    check.add_argument("--jar", type=Path, required=True)
    check.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.source, args.destination, args.antiword)
    else:
        report = dict(status="PASS", package_sha256=sha256_file(args.jar), script_sha256=sha256_file(__file__),
                      method="Allele-count reconstruction from published genotype strata with alternate-allele orientation",
                      sources=["10.1371/journal.pone.0004137", "PMC2987360"],
                      genotyped_sites=9, comparison_fields=FIELDS,
                      paper_tables=json.loads((args.destination/"table-comparisons.json").read_text()),
                      comparisons={e: compare(args.destination,e) for e in args.engines})
        with args.out.open("x") as out:
            json.dump(report,out,indent=2,allow_nan=False)
            out.write("\n")
