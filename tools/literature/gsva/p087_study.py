"""Recover, execute and compare the public expression analysis in liver study P087, Figure 7c."""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUTHORS = "src/Additional_Analysis/"
SIG = ("SAMac1vSAMac2_top100", "SAMac2vSAMac1_top100")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def verified_sources(work, receipt, restore=False):
    source = work / "sources"
    if restore:
        source.mkdir(parents=True, exist_ok=True)
    refs = read(receipt)["objects"]
    if len(refs) != len({f["file"] for f in refs}) or len(refs) != 6:
        raise ValueError("Unexpected P087 source set")
    for obj in refs:
        dest = source / obj["file"]
        if restore and not dest.is_file():
            uri = obj["uri"] + "#" + obj["generation"]
            subprocess.run(["gcloud", "storage", "cp", uri, str(dest)], check=True)
        if sha(dest) != obj["sha256"] or dest.stat().st_size != obj["bytes"]:
            raise ValueError(f"Incorrect source bytes for {dest.name}")
    return {obj["file"]: obj["sha256"] for obj in refs}


def prepare(args):
    w = args.work.resolve()
    verified_sources(w, args.receipt, restore=True)
    with zipfile.ZipFile(w / "sources/author-code.zip") as archive:
        for name in ("MDM_ActivationConditions_Analysis.R", "MDM_ActivationConditions_Plots.R"):
            (w / "sources" / name).write_bytes(archive.read(AUTHORS + name))
    subprocess.run([args.rscript, "--vanilla", str(HERE / "p087_prepare.R"), str(w)], check=True)


def original(args):
    cmd = [args.rscript, "--vanilla", str(HERE / "p087_original.R"), str(args.work.resolve()), str(args.out.resolve())]
    if args.r_library:
        cmd.append(str(args.r_library.resolve()))
    with args.log.open("x") as out:
        subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, check=True)


def package(args):
    cmd = ["java", "-XX:ActiveProcessorCount=4", "-Xmx2g", "-jar", str(args.jar), "gsva-score",
           "--edition", "2.6.15", "--kernel", "auto", "--matrix", str(args.work / "macrophage-expression.tsv.gz"),
           "--gene-sets", str(args.work / "human-samac-signatures.gmt"), "--min-size", "1", "--max-size", "2000",
           "--input-class", "matrix", "--rscript", args.rscript, "--out", str(args.out)]
    if args.r_library:
        cmd.extend(["--r-library", str(args.r_library.resolve())])
    subprocess.run(cmd, check=True)


def scores(file):
    with file.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames != ["sample_id", *SIG]:
            raise ValueError(f"Incorrect score header in {file}")
        rows = list(reader)
    values = {r["sample_id"]: tuple(float(r[k]) for k in SIG) for r in rows}
    if len(rows) != 67 or len(values) != 67 or any(not all(map(math.isfinite, v)) for v in values.values()):
        raise ValueError(f"Incomplete condition scores in {file}")
    return values


def compare(args):
    w = args.work
    src = verified_sources(w, args.receipt)
    ref = args.original / "scores.tsv"
    native = args.packaged / "results/scores.tsv"
    expected, observed = scores(ref), scores(native)
    if list(expected) != list(observed):
        raise ValueError("Public condition names/order differ")
    delta = {k: max(abs(row[i] - observed[name][i]) for name,row in expected.items()) for i,k in enumerate(SIG)}
    tol = 1e-12
    if max(delta.values()) > tol:
        raise ValueError(f"Original vs packaged scoring exceeds tolerance: {delta}")
    meta = read(w / "preparation.json")
    original_meta = read(args.original / "runtime.json")
    manifest = (args.packaged / "manifest.yaml").read_text()
    outputs = ("scores.tsv", "runtime.json", "coverage.tsv", "unmatched.tsv")
    result_hashes = {n: sha(args.packaged / "results" / n) for n in outputs}
    inputs = {n: sha(w / n) for n in ("macrophage-expression.tsv.gz", "human-samac-signatures.gmt")}
    if not all(h in manifest for h in [*result_hashes.values(), *inputs.values()]):
        raise ValueError("The packaged manifest differs from the original expression inputs or scored results")
    with (args.packaged / "results/coverage.tsv").open(newline="") as f:
        coverage = list(csv.DictReader(f, delimiter="\t"))
    with (args.packaged / "results/unmatched.tsv").open(newline="") as f:
        unmatched = list(csv.DictReader(f, delimiter="\t"))
    if (len(unmatched) != 35 or [int(g["present_before_upstream_filtering"]) for g in coverage] != [88, 77]
            or "Row-wise ECDF estimation with Gaussian kernels" not in (args.packaged / "gsva.log").read_text()):
        raise ValueError("Unexpected coverage or data-dependent GSVA kernel")
    from p087_figure import distribution, extract
    plot = extract(w / "sources/P087-paper.pdf")
    cloud = distribution(ref, plot)
    ranknames = ("SAMac1", "SAMac2")
    plot_summary = {k:v for k,v in plot.items() if k != "tiles"}
    plot_summary.update(displayed_rows=len(plot["tiles"]), score_columns=list(ranknames), calibrated_score_distribution=cloud,
                        approximate_score_ranges={s:[min(t[s]["approximate_score"] for t in plot["tiles"]),
                                                     max(t[s]["approximate_score"] for t in plot["tiles"])] for s in ranknames})
    archive = w / "sources/author-code.zip"
    with zipfile.ZipFile(archive) as z:
        names = z.namelist()
        members = [AUTHORS + name for name in ("MDM_ActivationConditions_Analysis.R", "MDM_ActivationConditions_Plots.R")]
        members.append("src/Human_LiverAtlas/Atlas Creation/03_MP.Rmd")
        files = {n: hashlib.sha256(z.read(n)).hexdigest() for n in members}
        required = ["SAMac1vsSAMac2.csv", "activationConditions_PR.csv", "samac_activation_conditions.GSVA.csv"]
        missing = [n for n in required if not any(Path(p).name == n for p in names)]
    study = {
        "paper": "P087", "doi": "10.1038/s41588-026-02774-w", "figure": "7c", "source_series": "GSE47189",
        "analysis": "Expression-based comparison of two human liver scar-associated macrophage signatures across publicly deposited human monocyte/macrophage microarray conditions.",
        "stage": "Original modern GSVA and typed CLI on the same reconstructed input, plus an independent reading of the published heatmap.",
        "archives": {"study_code": "https://zenodo.org/records/21997255", "release": "RamachandranOLR1_V3",
                     "release_date": "2026-08-18", "zenodo_md5": "2b908838807e2b5ec59ade2be1ee513d",
                     "archived_sources": "P087-REFERENCES-GCS.json", "official_source_sha256": src,
                     "source_member_sha256": files, "absent_intermediates": missing},
        "source_attribution": {"human_signature_table": "Supplementary Table 11 contains the human signed avg_log2FC. Table 15 contains mouse transcription-factor motif enrichment.",
                               "differential_expression_source": "03_MP.Rmd lines 672–683 use SAMac1 as the first identity, SAMac2 as the second and save signed markers. The Figure 7c script independently sorts both directions and takes 100 per direction.",
                               "paper_gsva_version": None,
                               "verified_implementation": "Original GSVA 2.6.15 parameter-object API on a dense real-valued matrix. The authors used gsvaParam(mat, lists, maxSize=2000), then gsva(gsvaPar).",
                               "numerical_figure_source": "The authors’ plotting CSV and external condition-order CSV are absent from the original archive. Statistical source workbook contains Fig. 7E/G/H/J/K/L. Figure 7c itself supplies two published columns of encoded colors."},
        "preparation": meta, "original_runtime": original_meta, "packaged_jar_sha256": sha(args.jar),
        "packaged_coverage": coverage, "packaged_result_sha256": result_hashes,
        "packaged_warnings": (args.packaged / "WARNINGS.md").read_text().splitlines(),
        "effective_kernel": "Both the original parameter object and the packaged GSVA 2.6.15 execution use auto on the 67-column double matrix. Upstream logs explicitly report Gaussian kernels.",
        "numeric_comparison": {"conditions": len(expected), "gene_sets": len(SIG), "finite_scores": 134,
                               "sample_order_and_signature_labels_identical": True, "absolute_tolerance": tol,
                               "maximum_absolute_difference_per_signature": delta, "original_tsv_sha256": sha(ref),
                               "packaged_tsv_sha256": sha(native)},
        "input_sha256": inputs,
        "plotted_scores": plot_summary,
        "recovery": ["Use p087_study.py prepare --work WORK --receipt P087-REFERENCES-GCS.json to restore the six complete original inputs and generate the source-ordered matrix and GMT.",
                     "Use original with --out ORIGINAL --log NEW_LOG and package with --jar FINAL_JAR --out PACKAGED; both accept --work WORK --rscript RSCRIPT and --r-library QUALIFIED_BIOCONDUCTOR_LIBRARY.",
                     "Use compare --work WORK --original ORIGINAL --packaged PACKAGED --receipt P087-REFERENCES-GCS.json --jar FINAL_JAR --out CHECK.json; PyMuPDF reads the original PDF heatmap pixel values. p087_figure.py optionally emits all 134 individual tile estimates."],
    }
    args.out.write_text(json.dumps(study, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    actions = p.add_subparsers(dest="action", required=True)
    for name in ("prepare","original","package","compare"):
        s = actions.add_parser(name)
        s.add_argument("--work", type=Path, required=True)
        if name in ("prepare","compare"):
            s.add_argument("--receipt", type=Path, required=True)
        if name != "compare":
            s.add_argument("--rscript", default="Rscript")
        if name != "prepare":
            s.add_argument("--out", type=Path, required=True)
        if name in ("original","package"):
            s.add_argument("--r-library", type=Path)
        if name == "original":
            s.add_argument("--log", type=Path, required=True)
        if name in ("package","compare"):
            s.add_argument("--jar", type=Path, required=True)
        if name == "compare":
            s.add_argument("--original", type=Path, required=True)
            s.add_argument("--packaged", type=Path, required=True)
    args = p.parse_args()
    {"prepare": prepare, "original": original, "package": package, "compare": compare}[args.action](args)


if __name__ == "__main__":
    main()
