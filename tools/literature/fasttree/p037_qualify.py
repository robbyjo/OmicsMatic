"""Qualify the released FastTree Java command on a newly reconstructed P037 alignment."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

EXE_SHA = "25b5e0fd6cdb71a7e6f3b3fb35377ab89164144df3cb333bd5f2659ec3e8e769"
FIGURE_SHA = "b69e3bb5411dbd5a81a7013b484949e8487b3340cb441133f5b0454e48b36b95"


def sha(path):
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def compare(args):
    jar = args.jar.resolve(strict=True)
    exe = args.executable.resolve(strict=True)
    if sha(jar) != args.jar_sha256 or sha(exe) != EXE_SHA or sha(args.figure) != FIGURE_SHA:
        raise ValueError("JAR, original executable, or published figure input differs from the recorded checksum")
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    alignment = (args.markers / "seven-taxa.faa").resolve(strict=True)
    fixture = json.loads((args.markers / "marker-verification.json").read_text())
    markers = fixture["marker_presence"]
    pres = {k:sum(k in val for val in markers.values()) for k in fixture["taxa"]}
    if len(pres) != 7 or len(markers) != 43:
        raise ValueError("The supplied reconstruction does not have the expected 43 markers and seven genomes")
    direct = root / "direct"
    direct.mkdir()
    tree = direct / "tree.nwk"
    with tree.open("xb") as stdout, (direct / "original.log").open("xb") as stderr:
        subprocess.run([str(exe), "-gamma", str(alignment)], stdout=stdout, stderr=stderr, check=True)
    packaged = root / "packaged"
    subprocess.run(["java", "-jar", str(jar), "fasttree", "infer", "--alignment", str(alignment),
                    "--type", "protein", "--model", "jtt", "--gamma", "--version", "2.1.10",
                    "--executable", str(exe), "--out", str(packaged)], check=True)
    if tree.read_bytes() != (packaged / "results/tree.nwk").read_bytes():
        raise ValueError("Full original and packaged Newick bytes differ")
    subprocess.run([args.rscript, "--vanilla", str(Path(__file__).with_name("p037_tree.R")),
                    str(tree), str(args.figure.resolve(strict=True)), str(direct)], check=True)
    fig = json.loads((direct / "private-figure-comparison.json").read_text())
    if fig["display_pairs"] != 15:
        raise ValueError("All six-isolate pair distances must be compared")
    receipt = {
        "jar_sha256": args.jar_sha256, "original_version": "2.1.10", "original_executable_sha256": EXE_SHA,
        "taxa": {"study_isolates": 6, "outgroup": 1, "historical_total": 18, "historical_MAGs": 11},
        "reconstructed_input": True, "marker_count": len(markers),
        "checkm": "1.1.3", "alignment_columns": fixture["columns"],
        "complete_study_isolates": sum(k != "VPI_5482" and v == len(markers) for k,v in pres.items()),
        "outgroup_markers": pres["VPI_5482"], "model": "protein JTT, CAT20 followed by Gamma20 rescaling",
        "native_original_newick_byte_exact": True,
        "newick_comparison_scope": "Full original output, including tip labels, branch lengths and local supports",
        "figure_comparison": {"source_figure_sha256": FIGURE_SHA, "source": "published Fig. 4a vector strokes",
            "historical_alignment_recovered": False, "historical_machine_newick_recovered": False,
            "published_tip_count": 17, "projected_isolates": 6, "all_pairwise_distances_compared": fig["display_pairs"],
            "rooted_projection_matches": fig["rooted_topology_matches"],
            "nontrivial_rooted_clades_matched": fig["matching_nontrivial_clades"],
            "nontrivial_rooted_clades_tested": len(fig["expected_clades"]),
            "distance_ranks_agree": abs(fig["correlation_spearman"] - 1.0) < 1e-12,
            "all_distance_values_agree_at_display_precision": fig["all_15_exact_at_seven_printed_decimals"]},
        "scope": "New seven-taxon fit of the six released P037 isolates and the named outgroup strain; Fig. 4a is an approximate graphical benchmark. The paper's 11 MAG sequences, original combined alignment and original Newick were not recovered from the cited archives."}
    (root / "P037-COMPARISON.json").write_text(json.dumps(receipt,indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","executable","markers","figure","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--jar-sha256",required=True)
    parser.add_argument("--rscript",default="Rscript")
    compare(parser.parse_args())
