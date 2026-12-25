#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the packaged retained panel end to end against synthetic genotypes and CBIIT LDSC."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

from panels import (ABS, BASE_SE_ABS, COMMIT, FIELDS, REL, SOURCES, QuietLog, check_source,
                    digest, read, require, write)

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "src/test/resources/magma"
TEMPLATE = ROOT / "examples/ldsc-reference/binary-annotations/request.json"
BLOCKS = 40
LABELS = ["base", "STRONG", "CONTROL", "MIXED"]
COLUMNS = [name + "L2_0" for name in LABELS]


def invoke(d, name, cmd):
    log = d / (name + ".txt")
    with log.open("xb") as stream:
        proc = subprocess.run(cmd, cwd=d, stdin=subprocess.DEVNULL, stdout=stream,
                              stderr=subprocess.STDOUT, timeout=180)
    if proc.returncode:
        raise RuntimeError(f"{name} failed ({proc.returncode})\n" + log.read_text(errors="replace")[-2000:])


def synthetic(d, np, stats):
    """Introduce rare, monomorphic and all-heterozygote markers in a private copy."""
    for suffix in ("bim", "fam"):
        shutil.copyfile(DATA / ("reference." + suffix), d / ("reference." + suffix))
    bed = bytearray((DATA / "reference.bed").read_bytes())
    require(len(bed) == 3 + 995 * 40 and bed[:3] == bytes([108, 27, 1]), "Unexpected BED")
    for i in range(0, 995, 41):
        bed[3+40*i:3+40*(i+1)] = bytes([2]) + bytes(39)
    bed[43:83] = bytes(40)
    bed[83:123] = bytes([170])*40
    (d / "reference.bed").write_bytes(bed)
    calls = np.frombuffer(bed, dtype=np.uint8, offset=3).reshape(995, 40, 1)
    codes = ((calls >> np.array([0, 2, 4, 6])) & 3).reshape(995, 160)
    require(not (codes == 1).any(), "Unexpected missing genotype")
    dosage = np.array([0., math.nan, 1., 2.])[codes]
    frequency = dosage.mean(axis=1)/2
    maf = np.minimum(frequency, 1-frequency)
    keep = np.flatnonzero((maf > 0) & (dosage.std(axis=1) > 0))
    common = maf[keep] > .05
    require((len(keep), int(common.sum())) == (993, 968), "Unexpected genotype populations")
    ids = [s.split()[1] for s in (d / "reference.bim").read_text().splitlines()]
    genes = read(DATA / "genes.tsv")
    write(d / "coords", "GENE CHR START END",
          [(r["gene_id"], r["chromosome"], r["start"], r["end"]) for r in genes])
    memberships = {}
    for line in (DATA / "annotation.genes.annot.txt").read_text().splitlines():
        if line and not line.startswith("#"):
            gene, _, *markers = line.split()
            memberships[gene] = set(markers)
    manifest, annotations = [], [set(ids)]
    for line in (DATA / "sets.annot").read_text().splitlines():
        label, *members = line.split()
        (d / (label + ".list")).write_text("\n".join(members) + "\n")
        manifest.append([label, ".", label + ".list", 0])
        annotations.append(set().union(*(memberships[g] for g in members)))
    write(d / "tracks.tsv", "annotation bed gene_set window", manifest)
    matrix = np.array([[int(s in group) for group in annotations] for s in ids])
    require(matrix.sum(axis=0).tolist() == [995, 97, 101, 334], "Unexpected gene assignments")
    printed = keep[keep % 7 != 0]
    write(d / "print.tsv", "variant", [[ids[i]] for i in printed])
    gwas = read(DATA / "gwas.tsv")
    require([r["variant_id"] for r in gwas] == ids, "GWAS order changed")
    # Only Z squared enters this fit. No signed effects can be inferred.
    write(d / "trait.tsv", "SNP Z N", [(r["variant_id"], stats.norm.isf(float(r["p"])/2), r["n"])
                                        for i, r in enumerate(gwas) if i % 13])
    write(d / "traits.tsv", "trait file", [["synthetic", "trait.tsv"]])
    return ids, keep, printed, common, matrix, maf, dosage


def prepare(args, np, stats):
    d = args.out
    ids, keep, printed, common, matrix, maf, dosage = synthetic(d, np, stats)
    invoke(d, "make", [args.java, "-jar", args.jar, "ldsc-tools", "make-annot",
                       "--bimfile", "reference.bim", "--genome-build", "GRCh37", "--coordinate", "bp",
                       "--annotations", "tracks.tsv", "--gene-coord-file", "coords", "--include-base",
                       "true", "--out", "tracks"])
    request = json.loads(TEMPLATE.read_text())
    request.update(reference_table="tracks/reference.tsv", print_variants="print.tsv",
                   print_policy="require-retained", export_panel=True, coordinate_units="bp",
                   window=1000, chunk_size=1, annotations=LABELS, out="panel",
                   data_provenance="Altered synthetic MAGMA test fixture with 160 samples",
                   coordinate_provenance="Synthetic positions with a placeholder assembly label",
                   annotation_provenance="Synthetic zero-flank gene sets")
    (d / "request.json").write_text(json.dumps(request))
    invoke(d, "score", [args.java, "-cp", args.jar, "org.jlinalg.cli.LdscReferenceCli",
                        "--request", "request.json"])
    panel = d / "panel"
    require((panel / "COMPLETED.json").is_file() and json.loads((panel / "analysis.json").read_text())
            ["result_admitted"] is True, "Reference scores unadmitted")
    for file, pin in json.loads((panel / "manifest.json").read_text()).items():
        require(digest(panel / file) == pin["sha256"], f"Panel file changed: {file}")
    freq = read(panel / "reference.frq")
    with gzip.open(panel / "reference.annot.gz", "rt") as stream:
        annot = list(csv.DictReader(stream, delimiter="\t"))
    with gzip.open(panel / "reference.l2.ldscore.gz", "rt") as stream:
        scores = list(csv.DictReader(stream, delimiter="\t"))
    pos = np.array([int(s.split()[3]) for s in (d / "reference.bim").read_text().splitlines()])
    for a, f, i in zip(annot, freq, keep, strict=True):
        for row in (a, f):
            require((row["SNP"], row["CHR"], int(row["BP"])) == (ids[i], "1", pos[i]), "Wrong locus")
        require(float(a["CM"]) == 0 and float(f["MAF"]) == maf[i], "Wrong map or frequency")
        require([float(a[x]) for x in LABELS] == matrix[i].tolist(), "Wrong annotation")
    require([s["SNP"] for s in scores] == [ids[i] for i in printed], "Wrong printed set")
    r2 = np.corrcoef(dosage[keep])**2
    unbiased = r2 - (1-r2)/158
    window = np.abs(pos[keep, None]-pos[keep]) <= 1000
    expected = ((unbiased * window) @ matrix[keep])[np.searchsorted(keep, printed)]
    observed = np.array([[float(s[x+"L2"]) for x in LABELS] for s in scores])
    np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-12)
    # Weight components only for this synthetic control.
    write(d / "wt.l2.ldscore.gz", "CHR SNP BP L2", [[s[k] for k in ("CHR", "SNP", "BP", "baseL2")]
                                                     for s in scores])
    return dict(input=len(ids), retained=len(keep), common=int(common.sum()), printed=len(printed),
                checked_scores=int(observed.size), max_score_error=float(np.max(np.abs(observed-expected))),
                synthetic_bed_sha256=digest(d / "reference.bed")), matrix[keep], common


def compare(args, ss, reg, np, all_m, annotations):
    d = args.out
    case = "all" if all_m else "common"
    prefix = "panel/reference"
    choice = ["--not-m-5-50", "true"] if all_m else ["--frqfile", prefix]
    invoke(d, "fit-" + case, [args.java, "-jar", args.jar, "ldsc-tools", "partitioned",
                               "--traits", "traits.tsv", "--ref-ld", prefix, "--w-ld", "wt",
                               "--out", case, "--overlap-annot", "true", "--audit-variants", "yes",
                               "--n-blocks", str(BLOCKS), *choice])
    ref = str(d / prefix)
    cfg = SimpleNamespace(ref_ld=ref, ref_ld_chr=None, w_ld=str(d / "wt"), w_ld_chr=None,
                          M=None, not_M_5_50=all_m)
    m, w, cols, rows, _ = ss._read_ld_sumstats(cfg, QuietLog(), str(d / "trait.tsv"))
    require(cols.tolist() == COLUMNS, "Wrong LD score columns")
    ov, universe = ss.ps.annot([ref], frqfile=None if all_m else ref)
    require(universe == len(annotations), "Incorrect overlap population")
    np.testing.assert_array_equal(m[0], annotations.sum(axis=0))
    np.testing.assert_array_equal(ov, annotations.T @ annotations)
    rows = rows.loc[rows.Z**2 < max(80., .001 * rows.N.max())]
    ids = rows.SNP.tolist()
    fit = reg.Hsq((rows.Z**2).to_numpy().reshape((-1, 1)), rows[cols].to_numpy(),
                  rows[[w]].to_numpy(), rows[["N"]].to_numpy(), m, n_blocks=BLOCKS,
                  intercept=None, old_weights=True)
    overlap = fit._overlap_output(cols, ov, m, universe, True).to_dict(orient="records")
    totals = dict(h2=fit.tot, se=fit.tot_se, intercept=fit.intercept,
                  intercept_se=fit.intercept_se, mean_chisq=fit.mean_chisq, lambda_gc=fit.lambda_gc)
    output = d / case / "trait-1"
    estimate, = read(d / case / "estimates.tsv")
    require(int(estimate["retained"]) == len(ids) and [r["SNP"] for r in read(output / "snps.tsv")] == ids,
            "Regression SNP set or order differs")
    counts = {"numbers": 0, "missing": 0}
    maxima = {}

    def check(name, actual, expected, base=False):
        if str(expected) == "NA":
            require(actual == "NA", f"{case} {name} expected NA")
            counts["missing"] += 1
            return
        a, e = float(actual), float(expected)
        if base and name in ("proportion_h2_se", "enrichment_se"):
            name = "base_" + name
            require(0 <= a <= BASE_SE_ABS and 0 <= e <= BASE_SE_ABS, f"{case} {name} expected zero")
        else:
            require(math.isfinite(a) and math.isfinite(e) and math.isclose(a, e, abs_tol=ABS, rel_tol=REL),
                    f"{case} {name} expected {e}, received {a}")
        maxima[name] = max(maxima.get(name, 0), abs(a-e))
        counts["numbers"] += 1

    for field, value in totals.items():
        check(field, estimate[field], value)
    for a, o, name in zip(read(output / "overlap.tsv"), overlap, COLUMNS, strict=True):
        require(a["annotation"] == name == o["Category"], "Annotation order differs")
        for field, key in FIELDS.items():
            check(field, a[field], o[key], name == "baseL2_0")
        check("enrichment_log_p", a["enrichment_log_p"],
              "NA" if o["Enrichment_p"] == "NA" else math.log(float(o["Enrichment_p"])))
    bounds = reg.jk.Jackknife.get_separators(len(ids), BLOCKS)
    for i, row in zip(range(BLOCKS), read(output / "deletes.tsv"), strict=True):
        require((int(row["block"]), int(row["start"]), int(row["end"])) == (i+1, bounds[i], bounds[i+1]),
                f"Block {i+1} boundaries differ")
        for name, value in zip(COLUMNS, fit.part_delete_values[i], strict=True):
            check("delete_coefficient", row[name], value)
        check("delete_intercept", row["intercept"], fit.intercept_delete_values[i])
    return dict(universe=int(universe), m=m[0].tolist(), overlap=np.asarray(ov).tolist(), retained=len(ids),
                h2=float(estimate["h2"]), se=float(estimate["se"]), blocks=BLOCKS, checks=counts,
                maximum_absolute_errors=maxima)


def boundary(args, ss):
    """Test the strict MAF cutoff with both allele orientations of 1/20."""
    d = args.out / "cutoff"
    d.mkdir()
    (d / "reference.fam").write_text("".join(f"F{i} I{i} 0 0 1 -9\n" for i in range(10)))
    (d / "reference.bim").write_text("1 low 0 12 A G\n1 high 0 34 A G\n")
    (d / "reference.bed").write_bytes(bytes([108, 27, 1, 2, 0, 0, 254, 255, 15]))
    (d / "reference.tsv").write_text("variant\tcoordinate\nlow\t12\nhigh\t34\n")
    q = json.loads(TEMPLATE.read_text())
    q.update(annotation_mode="unpartitioned", annotations=["base"], export_panel=True,
             window=0, chunk_size=1, coordinate_units="bp", minimum_maf=0,
             data_provenance="Two synthetic variants with complementary allele counts",
             coordinate_provenance="Two synthetic BIM positions", annotation_provenance="All retained")
    (d / "request.json").write_text(json.dumps(q))
    invoke(d, "score", [args.java, "-cp", args.jar, "org.jlinalg.cli.LdscReferenceCli", "--request", "request.json"])
    base = d / "result/reference"
    frq = str(base) + ".frq"
    values = [r["MAF"] for r in read(Path(frq))]
    require(list(map(float, values)) == [.05, 1-.95], "Lost native MAF precision")
    frame = ss.ps.frq_parser(frq, None)
    require(frame.SNP.tolist() == ["low", "high"] and (frame.FRQ > .05).tolist() == [False, True],
            "Upstream frequency parser changed the strict threshold")
    ov, n = ss.ps.annot([str(base)], frqfile=str(base))
    require(n == 1 and ov[0, 0] == 1 and float((d / "result/reference.l2.M_5_50").read_text()) == 1,
            "Mismatch at the strict MAF boundary")
    return dict(exported=values, upstream=frame.FRQ.tolist(), selected=frame.SNP[frame.FRQ > .05].tolist())


def rejected(args):
    d = args.out
    rows = (d / "panel/reference.frq").read_text().splitlines()
    rows[1], rows[2] = rows[2], rows[1]
    (d / "swapped.frq").write_text("\n".join(rows) + "\n")
    codes = {}
    for prefix, code, message in (("swapped", 2, "Expected matching SNP"), ("missing", 3, "Restore missing")):
        folder = "rejected-" + prefix
        proc = subprocess.run([args.java, "-jar", args.jar, "ldsc-tools", "partitioned",
                               "--traits", "traits.tsv", "--ref-ld", "panel/reference", "--w-ld", "wt",
                               "--overlap-annot", "true", "--frqfile", prefix, "--out", folder],
                              cwd=d, capture_output=True, timeout=180, text=True)
        require(proc.returncode == code and message in proc.stderr and "No batch results admitted" in proc.stderr,
                f"Unexpected exit or diagnostics for {prefix} frequencies")
        require((d / folder / "analysis-status.json").is_file() and not (d / folder / "estimates.tsv").exists(),
                f"Unexpected failure output for {prefix} frequencies")
        status = json.loads((d / folder / "analysis-status.json").read_text())
        require(status["admitted_traits"] == 0 and status["exit_code"] == code, "Unexpected admission")
        codes[prefix] = code
    return codes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "ldsc", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    args.jar = args.jar.resolve(strict=True)
    args.ldsc = args.ldsc.resolve(strict=True)
    args.out = args.out.resolve()
    args.out.mkdir()
    check_source(args.ldsc)
    sys.path.insert(0, str(args.ldsc))
    from ldscore import sumstats, regressions
    import numpy, scipy, pandas, bitarray
    from scipy import stats
    for name, module in sys.modules.copy().items():
        if name == "ldscore" or name.startswith("ldscore."):
            path = Path(module.__file__).resolve()
            require(path.parent == args.ldsc / "ldscore" and path.name in SOURCES,
                    f"Unexpected imported LDSC module {name} from {path}")
    versions = dict(python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__,
                    pandas=pandas.__version__, bitarray=bitarray.__version__)
    control, matrix, common = prepare(args, numpy, stats)
    result = dict(commit=COMMIT, versions=versions, synthetic=control)
    for all_m in (False, True):
        result["all" if all_m else "common"] = compare(args, sumstats, regressions, numpy, all_m,
                                                        matrix if all_m else matrix[common])
    result["rejected"] = rejected(args)
    result["boundary"] = boundary(args, sumstats)
    check_source(args.ldsc)
    (args.out / "checks.json").write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
