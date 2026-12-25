# SPDX-License-Identifier: GPL-3.0-or-later
"""PRS-CS author example on common markers with empirical European 1000 Genomes LD."""
import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np

from compare import LOCK, PROFILE, ROOT, TEMPLATE, compare, digest, require, run

PINS = {"sumstats_se.txt": "7997ab4f173bbf56b234fe08af2454dd0956184dfcfdceed6d033e11defab223",
        "test.bim": "b0ae33a47afec03c0e0b15e210cf40df1e3059dc7390d60ed4bfecd99d70e5b2"}


def prepare(folder, data, panel):
    for name, sha in PINS.items():
        require(digest(data / name) == sha, "Unexpected author input "+name)
    pins = json.loads((ROOT / "docs/literature/gsa-mixer/ORIGINAL-REFERENCES.json").read_bytes())
    known = {Path(r["path"]).name: r["sha256"] for r in pins["files"]}
    for ext in (".bed", ".bim", ".fam"):
        require(digest(panel.with_suffix(ext)) == known["g1000_eur_hm3_chr21to22"+ext], "Panel "+ext)
    n = len(panel.with_suffix(".fam").read_text().splitlines())
    markers = [s.split() for s in panel.with_suffix(".bim").read_text().splitlines()]
    target = {s.split()[1]: s.split() for s in (data / "test.bim").read_text().splitlines()}
    indices = [i for i, m in enumerate(markers) if m[1] in target]
    require(n == 503 and len(indices) == 997 and len(target) == 1000, "Unexpected overlap")
    bed = panel.with_suffix(".bed").read_bytes()
    require(bed[:3] == b"\x6c\x1b\x01", "Wrong BED layout")
    packed = np.frombuffer(bed[3:], dtype="u1").reshape(len(markers), (n+3)//4)[indices]
    indices_by_sample = np.arange(n)
    code = (packed[:, indices_by_sample//4] >> (2*(indices_by_sample % 4))) & 3
    require(not (code == 1).any(), "Missing genotypes")
    calls = np.array([2., np.nan, 1., 0.])[code]
    frequencies = calls.mean(axis=1)/2
    rows = ["CHR SNP BP A1 A2 MAF"]
    names = []
    for i, f in zip(indices, frequencies):
        chrom, name, _, bp, a1, a2 = markers[i]
        require(chrom == target[name][0] == "22" and bp == target[name][3] and 0 < f < 1, name)
        rows.append(f"{chrom} {name} {bp} {a1} {a2} {f:.17g}")
        names.append(name.encode("ascii"))
    ref = folder / "ldblk_1kg_empirical"
    ref.mkdir(parents=True)
    (ref / "snpinfo_1kg_hm3").write_text("\n".join(rows)+"\n", encoding="ascii")
    # Consecutive blocks are a validation choice, independent of the authors' LD release.
    with h5py.File(ref / "ldblk_1kg_chr22.hdf5", "w") as h:
        for ordinal, start in enumerate(range(0, len(names), 64), 1):
            g = h.create_group(f"blk_{ordinal}")
            g.create_dataset("snplist", data=np.array(names[start:start+64], dtype="S24"))
            g.create_dataset("ldblk", data=np.corrcoef(calls[start:start+64]), compression="gzip")
    return ref, sorted(set(target)-{s.decode("ascii") for s in names})


def main(args):
    dest, data = args.out.resolve(), args.data.resolve()
    spec = json.loads(LOCK.read_bytes())["profiles"][PROFILE]
    source = args.home.resolve() / "sources" / PROFILE
    for name, record in spec["files"].items():
        require(digest(source / name) == record["sha256"], name)
    ref, excluded = prepare(dest, data, args.panel.resolve())
    summary = data / "sumstats_se.txt"
    python = [sys.executable, "-B", source / "PRScs.py", "--ref_dir="+str(ref),
              "--bim_prefix="+str(data/"test"), "--sst_file="+str(summary),
              "--n_gwas=200000", "--chrom=22", "--phi=1e-2", "--seed=1193", "--write_psi=TRUE",
              "--n_iter=1000", "--n_burnin=500", "--thin=5", "--beta_std=FALSE"]
    for mode in ("mean", "draws"):
        d = dest / mode
        d.mkdir()
        run([*python, "--write_pst="+str(mode == "draws").upper(), "--out_dir="+str(d/"result")], d, "python")
        print(mode, flush=True)
    opts = json.loads(TEMPLATE.read_bytes())
    opts.update(engine="native", chromosomes="22", iterations="1000", burnin="500", thin="5",
                reference=str(ref), summary=str(summary), seed="1193", phi="0.01", out="result")
    opts.update({"sample-size": "200000", "target-bim": str(data / "test.bim"),
                 "maximum-ld-cells": "100000", "maximum-posterior-cells": "200000",
                 "maximum-input-rows": "10000", "maximum-model-variants": "1500",
                 "maximum-retained-mib": "128", "maximum-report-mib": "64",
                 "gwas-population": "upstream-example", "ld-population": "EUR",
                 "assembly": "position-matched-example", "effect-units": "per-allele"})
    for i, jar in enumerate(args.jar):
        output = dest / str(i)
        output.mkdir()
        (output / "request.json").write_text(json.dumps(opts), encoding="utf8")
        run([args.java, "-jar", jar.resolve(), "prs-cs-tools", "--options-file", "request.json"], output, "java")
        result = dict(input_sha256=PINS, excluded=excluded, n_reference=503, n_gwas=200000, phi=.01,
                      blocks=16, iterations=1000, burnin=500, thin=5, seed=1193)
        for mode in ("mean", "draws"):
            result[mode] = compare(output/"result", dest/mode, mode, [22], True)
            require(result[mode]["rows"] == 997, "Empirical overlap")
        (output / "comparison.json").write_bytes((json.dumps(result, indent=2, sort_keys=True)+"\n").encode())
        print(i, result["draws"]["effects"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("out", "data", "panel", "home"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True, action="append")
    p.add_argument("--java", default="java")
    main(p.parse_args())
