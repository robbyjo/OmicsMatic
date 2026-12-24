# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic quantitative HTPv4 score and LD inputs for a REMETA 0.9.0 comparison."""
import gzip
import json
import math
import struct
import zlib
from pathlib import Path

HEADER = ("Name Chr Pos Ref Alt Trait Cohort Model Effect LCI_Effect UCI_Effect Pval AAF Num_Cases "
          "Cases_Ref Cases_Het Cases_Alt Num_Controls Controls_Ref Controls_Het Controls_Alt Info").split()
N = 10000
COHORTS = ("A", "B")
TRAIT = "Y"
BINS = ("0.001", "0.005", "0.01")
RHOS = ("0", "0.01", "0.04", "0.09", "0.16", "0.25", "0.5", "1")
MASKS = {"LOF": ("loss",), "CODING": ("loss", "miss")}
# Category, alternate counts in A and B, signed score z values in A and B.
# A zero count denotes an absent record. Boundary variants have 40, 200 or 400 copies
# across 40,000 alleles. The final variant in each set exceeds the 0.01 cutoff.
GENES = {
    "G1": [
        ("loss", 1, 0, 1.1, None),
        ("miss", 2, 2, -0.55, 1.05),
        ("loss", 4, 1, 1.85, -0.6),
        ("miss", 11, 29, 1.4, 0.85),
        ("loss", 39, 68, -0.9, -1.15),
        ("miss", 109, 91, 0.65, -0.3),
        ("loss", 155, 193, 0.45, 0.95),
        ("miss", 214, 186, 1.25, 1.4),
        ("loss", 225, 176, 3.8, 3.1),
    ],
    "G2": [
        ("loss", 0, 1, None, -1.35),
        ("miss", 1, 1, 0.72, -0.25),
        ("loss", 14, 6, -1.1, -1.55),
        ("miss", 19, 22, -0.65, 1.3),
        ("loss", 77, 65, 0.96, -0.75),
        ("miss", 113, 88, -0.51, -1.35),
        ("loss", 161, 154, -0.85, 0.3),
        ("miss", 184, 206, -1.6, -1.1),
        ("miss", 227, 214, -3.5, -3.2),
    ],
}


def number(x):
    return format(x, ".14g")


def text(path, lines):
    with path.open("x", encoding="ascii", newline="\n") as out:
        out.write("\n".join(lines) + "\n")


def bgzf(path, lines):
    """Write one deterministic, uncompressed DEFLATE block and the canonical BGZF EOF."""
    data = ("\n".join(lines) + "\n").encode("ascii")
    n = len(data)
    if not 0 < n <= 65505:
        raise ValueError("Expected one small BGZF block")
    header = bytes.fromhex("1f8b08040000000000ff060042430200")
    with path.open("xb") as out:
        out.write(header + struct.pack("<HBHH", n + 30, 1, n, 65535 - n))
        out.write(data + struct.pack("<II", zlib.crc32(data), n))
        out.write(header + bytes.fromhex("1b0003000000000000000000"))
    if gzip.decompress(path.read_bytes()) != data:
        raise ValueError(f"BGZF round-trip failed for {path.name}")


def prepare(root: Path):
    """Write to a caller-owned directory. All input files are created exclusively."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    scores = ["COHORT\tGENE\tID\tCATEGORY\tN\tAAC\tAAF\tSCORE\tVAR"]
    ld_rows = ["COHORT\tGENE\tID1\tID2\tCORR"]
    sets, annotations = [], []
    for s, cohort in enumerate(COHORTS):
        htp = ["\t".join(HEADER)]
        ld = []
        for g, (gene, variants) in enumerate(GENES.items(), 1):
            start = 1000*g
            all_ids, ids, variances, carriers = [], [], [], []
            for i, (category, a, b, za, zb) in enumerate(variants):
                pos = start + 10*i
                alt = "CGT"[i % 3]
                vid = f"1:{pos}:A:{alt}"
                all_ids.append(vid)
                if s == 0:
                    annotations.append(f"{vid} {gene} {category}")
                count, z = (b, zb) if s else (a, za)
                if count == 0:
                    continue
                # Heterozygous carriers. A shared pool gives positive pairwise LD.
                # Disjoint pools yield weak negative LD. Each site has private carriers.
                pool = (i + s + g) % 2
                shared = count // (3 + s)
                private = 500 + i*400
                carriers.append(set(range(150*pool, 150*pool + shared)) |
                                set(range(private, private + count - shared)))
                ids.append(vid)
                variance = count * (1 - count/N)
                variances.append(variance/N)
                score = z * math.sqrt(variance)
                beta, se = score/variance, 1/math.sqrt(variance)
                aaf = count/(2*N)
                p = math.erfc(abs(z) / math.sqrt(2))
                info = (f"REGENIE_BETA={number(beta)};REGENIE_SE={number(se)};"
                        f"SCORE={number(score)};SKATV={number(variance)};SOURCE=CTRL")
                row = [vid, "1", str(pos), "A", alt, TRAIT, cohort, "ADD-WGR", number(beta),
                       number(beta-1.96*se), number(beta+1.96*se), number(p), number(aaf),
                       str(N), str(N-count), str(count), "0", "NA", "NA", "NA", "NA", info]
                if len(row) != len(HEADER) or len(carriers[-1]) != count or max(carriers[-1]) >= N:
                    raise ValueError("Inconsistent synthetic carrier counts")
                htp.append("\t".join(row))
                scores.append("\t".join([cohort, gene, vid, category, str(N), str(count),
                                         number(aaf), number(score), number(variance)]))
            if s == 0:
                sets.append(f"{gene} 1 {start} " + ",".join(all_ids))
            entries = []
            for i, left in enumerate(carriers):
                for j in range(i+1, len(ids)):
                    right = carriers[j]
                    covariance = len(left & right)/N - len(left)*len(right)/(N*N)
                    corr = covariance/math.sqrt(variances[i]*variances[j])
                    entries.append(f"{i} {j} {number(corr)}")
                    ld_rows.append("\t".join((cohort, gene, ids[i], ids[j], number(corr))))
            ld.extend([gene, "1", " ".join(ids), " ".join(map(number, variances)),
                       str(len(entries)), *entries])
        bgzf(root / f"{cohort}.htp.gz", htp)
        text(root / f"{cohort}.ld.txt", ld)

    bgzf(root / "annotation.gz", annotations)
    text(root / "sets", sets)
    text(root / "masks", [k + " " + ",".join(v) for k, v in MASKS.items()])
    text(root / "groups", ["ALL LOF,CODING"])
    text(root / "scores.tsv", scores)
    text(root / "ld.tsv", ld_rows)
    metadata = dict(cohorts=COHORTS, n_per_cohort=N, trait=TRAIT, genes=list(GENES), masks=MASKS,
                    burden_bins=BINS, singleton="across", overall_aaf=True, skato_min_aac=1,
                    acatv_min_aac=5, rho=RHOS, synthetic=True, scores=len(scores)-1, pairs=len(ld_rows)-1)
    text(root / "metadata.json", [json.dumps(metadata, sort_keys=True, indent=2)])
    return metadata
