"""Prepare the published P183 overlap-regression and LAVA locus inputs from the open GWAS editions."""

import argparse
from collections import defaultdict, Counter
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
import shutil
from statistics import NormalDist
import tarfile
import zipfile

BLOCK = (1658, 11, 46316006, 48066366)
# The Table S5 GWAS_Locus coordinate is the start of the window, 500 kb before its lead.
WINDOW_STARTS = {"rs11039266": 47032395, "rs11039182": 46846723, "rs1064608": 47140429}
LEADS = {
    "rs11039266": 47532395,
    "rs11039182": 47346723,
    "rs1064608": 47640429,
    "rs12798346": 47583121,
}
FILES = {
    "AAM": "menarche.zip",
    "Neuroticism": "neuroticism.gz",
    "CP": "Davies2018_OPEN_DATASET_summary_results.txt",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
NORMAL = NormalDist()


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for part in iter(lambda: f.read(1048576), b""):
            h.update(part)
    return h.hexdigest()


def ld_files(src, target, archive):
    with tarfile.open(src / archive) as tar:
        for m in tar:
            # Some official archives include diagnostics and hidden macOS metadata.
            if not m.isfile() or not re.fullmatch(
                r"[A-Za-z0-9_]+/[A-Za-z0-9_.]+\.l2\.(?:ldscore\.gz|M|M_5_50)", m.name
            ):
                continue
            out = target / m.name
            out.parent.mkdir(exist_ok=True)
            with tar.extractfile(m) as f, out.open("xb") as o:
                shutil.copyfileobj(f, o)


def decode_reference(src, out):
    expected = tuple(map(str, BLOCK))
    loci = (
        (src / "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile").read_text().splitlines()
    )
    matches = [r for r in loci[1:] if r.split() == list(expected)]
    if len(matches) != 1:
        raise ValueError(
            "The original LAVA partition no longer contains the target interval"
        )
    (out / "locus.locfile").write_text(loci[0] + "\n" + matches[0] + "\n")
    ld = out / "ld"
    ld.mkdir()
    for archive in ("ld-scores.tgz", "ld-weights.tgz"):
        ld_files(src, ld, archive)
    weights = set()
    for p in (ld / "1000G_Phase3_weights_hm3_no_MHC").glob("*.l2.ldscore.gz"):
        with gzip.open(p, "rt") as f:
            if f.readline().split()[:3] != ["CHR", "SNP", "BP"]:
                raise ValueError("Wrong weight columns")
            weights.update(l.split()[1] for l in f)
    if len(weights) < 1000000:
        raise ValueError("Incomplete set of regression SNPs")
    indices = []
    loc_ids = set()
    seen_leads = {}
    coord = defaultdict(list)
    by_rsid = {}
    with zipfile.ZipFile(src / "g1000_eur.zip") as z:
        fam = z.read("g1000_eur.fam")
        n = len(fam.splitlines())
        (out / "reference.fam").write_bytes(fam)
        if n != 503:
            raise ValueError("Wrong number of Phase 3 European reference subjects")
        with z.open("g1000_eur.bim") as f, (out / "reference.bim").open("xb") as b:
            for i, line in enumerate(f):
                chrom, rs, _, bp, a1, a2 = line.decode().split()
                is_local = chrom == str(BLOCK[1]) and BLOCK[2] <= int(bp) <= BLOCK[3]
                if not is_local and rs not in weights:
                    continue
                if is_local:
                    b.write(line)
                    indices.append(i)
                    loc_ids.add(rs)
                if rs in LEADS:
                    if int(bp) != LEADS[rs] or not is_local:
                        raise ValueError("P183 lead marker moved")
                    seen_leads[rs] = int(bp)
                if (
                    len(a1) != 1
                    or len(a2) != 1
                    or set(a1 + a2) - set("ACGT")
                    or a1 == a2
                ):
                    continue
                rec = (chrom, bp, rs, a1, a2)
                if rs in by_rsid:
                    raise ValueError("Duplicate retained reference marker: " + rs)
                by_rsid[rs] = rec
                coord[(chrom, bp)].append(rec)
        if seen_leads != LEADS or max(indices) - min(indices) + 1 != len(indices):
            raise ValueError("P183 lead anchors or contiguous reference markers differ")
        with z.open("g1000_eur.bed") as bed, (out / "reference.bed").open("xb") as b:
            header = bed.read(3)
            if header != bytes([108, 27, 1]):
                raise ValueError("Expected variant-major PLINK data")
            width = (n + 3) // 4
            bed.seek(3 + width * indices[0])
            bits = bed.read(width * len(indices))
            if len(bits) != width * len(indices):
                raise ValueError("Truncated reference genotype matrix")
            b.write(header)
            b.write(bits)
    with (out / "regression-alleles.tsv").open("w") as f:
        f.write("SNP\tA1\tA2\n")
        for rs in sorted(weights & by_rsid.keys()):
            _, _, _, a, b = by_rsid[rs]
            if b != a.translate(COMPLEMENT):
                f.write(f"{rs}\t{a}\t{b}\n")
    if not all(seen_leads[rs] - bp == 500000 for rs, bp in WINDOW_STARTS.items()):
        raise ValueError(
            "Published locus window starts differ from the original reference"
        )
    meta = dict(
        locus=BLOCK,
        anchors_grch37=seen_leads,
        published_gwas_window_starts=WINDOW_STARTS,
        reference_individuals=n,
        reference_locus_variants=len(indices),
        regression_weights_snp_ids=len(weights),
        regression_ids_in_reference=len(weights & by_rsid.keys()),
    )
    return weights, loc_ids, by_rsid, coord, meta


def match(a, b, r):
    target = {r[3], r[4]}
    return {a, b} == target or {
        a.translate(COMPLEMENT),
        b.translate(COMPLEMENT),
    } == target


def prepare_trait(trait, handle, out, weights, local, rsids, coords):
    header = handle.readline().split()
    columns = {
        "AAM": ["Markername", "Allele1", "Allele2", "Effect", "Pvalue"],
        "CP": [
            "Chromosome",
            "Position",
            "Markername",
            "Effect_allele",
            "Other_allele",
            "P-value",
            "Zscore",
        ],
        "Neuroticism": ["CHR", "POS", "RSID", "A1", "A2", "P", "Z", "N", "INFO_UKB"],
    }[trait]
    ids = [header.index(c) for c in columns]
    counts = Counter()
    seen = set()
    minimum = float("inf")
    maximum = 0
    duplicate = set()
    # Identify repeated rsIDs before fitting rather than picking a different row based on source order.
    tmp = out / (trait + "-candidate.tsv")
    with tmp.open("w") as t:
        for line in handle:
            counts["public_release_rows"] += 1
            x = line.split()
            raw = [x[i] for i in ids]
            if trait == "AAM":
                pos, a, b, beta, p0 = raw
                marker = pos.removeprefix("chr").split(":")
                if len(marker) != 2 or not marker[1].isdigit():
                    counts["non_snp_coordinate_or_indel_marker"] += 1
                    continue
                ch, bp = marker
                a = a.upper()
                b = b.upper()
                locus = coords.get((ch, bp))
                if not locus:
                    continue
                hits = [r for r in locus if match(a, b, r)]
                if len(hits) != 1:
                    counts["unmatched_or_ambiguous_position"] += 1
                    continue
                rs = hits[0][2]
                n = 252000.0
                info = "NA"
                if beta in ("NA", "NaN", ".") or p0 in ("NA", "NaN", "."):
                    counts["missing_effect_or_p"] += 1
                    continue
                p = float(p0)
                beta = float(beta)
                if (
                    not 0 < p / 2 <= 0.5
                    or not math.isfinite(beta)
                    or beta == 0
                    and p != 1
                ):
                    counts["unavailable_signed_z"] += 1
                    continue
                z = 0.0 if p == 1 else math.copysign(-NORMAL.inv_cdf(p / 2.0), beta)
            else:
                ch, bp, rs, a, b, p0, z0 = raw[:7]
                a = a.upper()
                b = b.upper()
                r = rsids.get(rs)
                if r is None:
                    continue
                if (ch, bp) != (r[0], r[1]) or not match(a, b, r):
                    counts["reference_position_or_alleles_differ"] += 1
                    continue
                if any(
                    v in ("NA", "NaN", ".")
                    for v in (p0, z0, raw[7] if trait == "Neuroticism" else "282014")
                ):
                    counts["missing_z_p_or_n"] += 1
                    continue
                p = float(p0)
                z = float(z0)
                n = float(raw[7]) if trait == "Neuroticism" else 282014.0
                info = raw[8] if trait == "Neuroticism" else "NA"
            if not all(map(math.isfinite, (p, z, n))) or not 0 <= p <= 1 or n <= 0:
                counts["nonfinite_or_out_of_range"] += 1
                continue
            if rs in seen:
                duplicate.add(rs)
            seen.add(rs)
            t.write(f"{rs}\t{a}\t{b}\t{p:.16g}\t{z:.16g}\t{n:.16g}\t{info}\n")
    counts["duplicate_candidate_ids"] = len(duplicate)
    with (
        tmp.open() as t,
        gzip.open(out / (trait + "-regression.tsv.gz"), "wt", compresslevel=1) as wg,
        (out / (trait + "-locus.tsv")).open("w") as lg,
    ):
        wg.write(
            "SNP\tA1\tA2\tP\tZ\tN" + ("\tINFO" if trait == "Neuroticism" else "") + "\n"
        )
        lg.write("SNP\tA1\tA2\tZ\tN\n")
        for l in t:
            rs, a, b, p, z, n, info = l.rstrip().split("\t")
            if rs in duplicate:
                continue
            if rs in local:
                lg.write("\t".join((rs, a, b, z, n)) + "\n")
                counts["locus_input_variants"] += 1
                minimum = min(minimum, float(n))
                maximum = max(maximum, float(n))
            if rs in weights:
                wg.write(
                    "\t".join(
                        (rs, a, b, p, z, n)
                        + ((info,) if trait == "Neuroticism" else ())
                    )
                    + "\n"
                )
                counts["regression_input_variants"] += 1
    tmp.unlink()
    return dict(counts=dict(counts), locus_sample_size_range=[minimum, maximum])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sources", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir()
    weights, local, rsids, coords, meta = decode_reference(args.sources, args.out)
    meta["traits"] = {}
    for trait, name in FILES.items():
        source = args.sources / name
        if trait == "AAM":
            with (
                zipfile.ZipFile(source) as z,
                z.open("Menarche_1KG_NatGen2017_WebsiteUpload.txt") as x,
                io.TextIOWrapper(x) as f,
            ):
                record = prepare_trait(
                    trait, f, args.out, weights, local, rsids, coords
                )
        else:
            with (
                gzip.open(source, "rt") if trait == "Neuroticism" else source.open()
            ) as f:
                record = prepare_trait(
                    trait, f, args.out, weights, local, rsids, coords
                )
        meta["traits"][trait] = dict(source_sha256=digest(source), **record)
        print(trait, record, flush=True)
    (args.out / "preparation.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    main()
