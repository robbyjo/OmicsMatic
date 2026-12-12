"""Exercise the unchanged academic DEM with a caller's neutral numerical fixture."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.feather as feather
import pyranges as pr
from pycistarget.motif_enrichment_dem import DEM, DEMDatabase, get_foreground_and_background_regions
from pycistarget.utils import region_names_to_coordinates, coord_to_region_names


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    source = pd.read_csv(args.fixture / "scores.tsv", sep="\t", index_col=0)
    motif_matrix = source.transpose().astype(np.float32)
    motif_matrix.index.name = "motifs"
    database = args.output / "control.regions_vs_motifs.scores.feather"
    motif_matrix["motifs"] = motif_matrix.index
    feather.write_feather(motif_matrix.reset_index(drop=True), database)
    annotation = args.output / "annotations.tbl"
    annotations = [[name, name.upper(), 0, 1, "gene is directly annotated"] for name in motif_matrix.index]
    for kind in ["similar motif", "orthologous gene", "similar motif, orthologous gene"]:
        annotations.append([motif_matrix.index[0], "CONTROL", 0, 1, kind])
    pd.DataFrame(annotations, columns=["#motif_id", "gene_name", "motif_similarity_qvalue",
                                       "orthologous_identity", "description"]).to_csv(annotation, sep="\t", index=False)
    df = pd.read_csv(args.fixture / "regions.tsv", sep="\t")
    regions = {group: pr.PyRanges(region_names_to_coordinates(list(values.region_id)))
               for group, values in df.groupby("group")}
    fg, bg = regions["foreground"], regions["background"]
    db = DEMDatabase(str(database))
    def exercise(name, p, fc, mean):
        model = DEM(fg, bg, name=name, species="homo_sapiens", adjpval_thr=p,
                    log2fc_thr=fc, mean_fg_thr=mean, motif_hit_thr=3.0,
                    path_to_motif_annotations=str(annotation), annotation_to_use=["Direct_annot", "Orthology_annot"])
        model.run(db)
        table = model.motif_enrichment.drop(columns=["Logo"])
        table.to_csv(args.output / (name + ".tsv"), sep="\t", index_label="motif")
        pd.DataFrame([(motif, region) for motif, hits in model.motif_hits["Database"].items() for region in hits],
                     columns=["motif","region"]).to_csv(args.output / (name + "-hits.tsv"), sep="\t", index=False)
        return table
    all_results = exercise("full", 1, -np.inf, -np.inf)
    exercise("paper", .05, .5, 0)
    exercise("equality", 1, 0, 0)
    thresholds = all_results.loc["up"]
    exercise("three-equalities", thresholds.Adjusted_pval, thresholds.Log2FC, thresholds.Mean_fg)
    result = {}
    for balanced in [False, True]:
        human = pd.DataFrame({"Chromosome":["chr1"],"Start":[1]}) if balanced else None
        a, b = get_foreground_and_background_regions([fg], [bg], max_bg_regions=5, genome_annotation=human,
                   balance_number_of_promoters=balanced, promoter_space=500, seed=555)
        result[str(balanced)] = {"size":len(b), "regions":sorted(coord_to_region_names(b))}
    (args.output / "background.json").write_text(json.dumps(result,indent=2) + "\n")
    # A full rank universe, including regions outside the two named foregrounds.
    # Only the first motif has a deliberately concentrated foreground leading edge.
    count = 1024
    ranks = np.array([np.random.default_rng(i).permutation(count) for i in range(48)], dtype=np.int16)
    ranks[0] = np.arange(count)
    db_region_ids = [f"chr1:{i*100+1}-{i*100+81}" for i in range(count)]
    ctx_frame = pd.DataFrame(ranks, columns=db_region_ids)
    ctx_frame["motifs"] = [f"CTX_{i:02}" for i in range(len(ranks))]
    feather.write_feather(ctx_frame, args.output / "control.regions_vs_motifs.rankings.feather")
    with annotation.open("a") as handle:
        for name in ctx_frame.motifs:
            handle.write(f"{name}\tTF_{name}\t0\t1\tgene is directly annotated\n")
    with (args.output / "sets.tsv").open("w") as handle:
        handle.write("collection\tset\tchrom\tstart\tend\n")
        for group,ranges in regions.items():
            for chrom,start,end in ranges.df.itertuples(index=False,name=None):
                handle.write(f"control\t{group}\t{chrom}\t{start}\t{end}\n")


if __name__ == "__main__":
    main()
