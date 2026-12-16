"""Prepare public BIP and SCZ summaries for P035 case-case sensitivity checks."""
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import json
import math
from pathlib import Path

from ccgwas_p035_release_inputs import digest

TOTAL_NEFF = {"BIP": 101963, "SCZ": 117498}
FULL_N = {"BIP": (41917, 371549), "SCZ": (53386, 77258)}
NEFF_FIELD = {"BIP": "NEFFDIV2", "SCZ": "NEFF"}
AUTOSOMES = {str(i) for i in range(1, 23)}
BASES = {"A", "C", "G", "T"}
LEADS = {"rs4950119", "rs10774603"}


def prepare(source, trait, output, mhc_start, mhc_end):
    if not 0 < mhc_start <= mhc_end:
        raise ValueError("Invalid hg19 MHC exclusion interval")
    variants = Counter()
    extrema, full_sample = {}, Counter()
    scenarios = ("documented",) if trait == "BIP" else ("header", "double")
    seen, duplicates = set(), set()
    target_stats = {name: Counter() for name in scenarios}
    lead_info = {}
    with ExitStack() as stack:
        data = stack.enter_context(gzip.open(source, "rt"))
        for line in data:
            if not line.startswith("##"):
                break
        fields = line.lstrip("#").split()
        required = ("ID", "CHROM", "POS", "A1", "A2", "FCON", "FCAS", "BETA", "SE", "PVAL", "NCAS", "NCON", "IMPINFO", NEFF_FIELD[trait])
        ix = [fields.index(name) for name in required]
        drafts = {name: stack.enter_context(gzip.open(output / (name + ".draft.gz"), "wt", compresslevel=1)) for name in scenarios}
        for handle in drafts.values():
            handle.write("SNP\tCHR\tBP\tEA\tNEA\tFRQ\tOR\tSE\tP\tNeff\n")
        for line in data:
            variants["source_rows"] += 1
            row = line.split()
            snp, chrom, pos, a1, a2, fcon, fcas, beta, se, prob, ncase, ncontrol, info, raw_n = (row[i] for i in ix)
            if not snp.startswith("rs") or not snp[2:].isdigit():
                variants["non_rsid"] += 1
                continue
            if chrom not in AUTOSOMES:
                variants["non_autosomal"] += 1
                continue
            if snp in seen:
                duplicates.add(snp)
            seen.add(snp)
            try:
                sample = float(raw_n)
                cases, controls = int(ncase), int(ncontrol)
                fc, fa, b, err, pval, quality = map(float, (fcon, fcas, beta, se, prob, info))
                bp = int(pos)
            except ValueError:
                variants["missing_numeric"] += 1
                continue
            if not all(map(math.isfinite, (sample, fc, fa, b, err, pval, quality))):
                variants["nonfinite"] += 1
                continue
            if cases <= 0 or controls <= 0 or sample <= 0 or not (0 <= fc <= 1 and 0 <= fa <= 1
                    and 0 <= pval <= 1 and err > 0 and 0 <= quality):
                variants["invalid_numeric"] += 1
                continue
            extrema["minimum"] = min(extrema.get("minimum", sample), sample)
            extrema["maximum"] = max(extrema.get("maximum", sample), sample)
            if (cases, controls) == FULL_N[trait]:
                full_sample[raw_n] += 1
            if a1 not in BASES or a2 not in BASES or a1 == a2:
                variants["non_snp"] += 1
                continue
            if a1 + a2 in ("AT", "TA", "GC", "CG"):
                variants["strand_ambiguous"] += 1
                continue
            af = (cases * fa + controls * fc) / (cases + controls)
            if quality <= 0.6 or min(af, 1 - af) <= 0.01:
                variants["info_or_maf"] += 1
                continue
            if chrom == "6" and mhc_start <= bp <= mhc_end:
                variants["mhc"] += 1
                continue
            if snp in LEADS:
                lead_info[snp] = {"chromosome": chrom, "position": bp, "effect": a1, "other": a2,
                                  "full_sample_counts": (cases, controls) == FULL_N[trait], "observed_neff_field": sample}
            for name in scenarios:
                neff = sample if name == "header" else 2 * sample
                if neff <= 0.5 * TOTAL_NEFF[trait]:
                    target_stats[name]["below_or_at_half_published_neff"] += 1
                    continue
                values = [snp, chrom, pos, a1, a2, fcon, format(math.exp(b), ".17g"), se, prob, format(neff, ".15g")]
                drafts[name].write("\t".join(values) + "\n")
                target_stats[name]["pre_dedup_rows"] += 1
    for name in scenarios:
        tmp = output / (name + ".draft.gz")
        dest = output / (name + ".tsv.gz")
        if not duplicates:
            tmp.rename(dest)
            target_stats[name]["exported"] = target_stats[name]["pre_dedup_rows"]
            continue
        with gzip.open(tmp, "rt") as inp, gzip.open(dest, "wt", compresslevel=1) as out:
            out.write(next(inp))
            for line in inp:
                if line.split("\t", 1)[0] in duplicates:
                    target_stats[name]["duplicate_id_rows_excluded"] += 1
                else:
                    out.write(line)
                    target_stats[name]["exported"] += 1
        tmp.unlink()
    return {"trait": trait, "source_sha256": digest(source, "sha256"), "source_fields": fields,
            "screen": dict(variants), "distinct_autosomal_rsids": len(seen), "duplicate_autosomal_rsids": len(duplicates),
            "source_neff_field": NEFF_FIELD[trait], "neff_range": extrema, "full_sample_rows": sum(full_sample.values()),
            "full_sample_neff_most_frequent": full_sample.most_common(3), "published_total_neff": TOTAL_NEFF[trait],
            "excluded_chr6_inclusive": [mhc_start, mhc_end], "case_control_counts": FULL_N[trait],
            "lead_identity": lead_info, "scenarios": target_stats,
            "output_sha256": {n: digest(output / (n + ".tsv.gz"), "sha256") for n in scenarios}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trait", choices=("BIP", "SCZ"))
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mhc-start", required=True, type=int)
    parser.add_argument("--mhc-end", required=True, type=int)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    result = prepare(args.source, args.trait, args.output, args.mhc_start, args.mhc_end)
    (args.output / "summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
