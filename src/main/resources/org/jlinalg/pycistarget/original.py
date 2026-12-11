"""Project-owned bridge to a separately installed, unchanged pycisTarget academic runtime."""
import argparse
import csv
import hashlib
import importlib.metadata as metadata
import json
import sys
import traceback
from contextlib import ExitStack
from pathlib import Path

PIN = "8cd78f110f4eeeb38d8f7006a1100a13d636d984"
SOURCES = {
    "utils.py": "c755cecdaa3e8e87d80a554f75e99bebd42fef9be783c1a5256661b52e67c512",
    "motif_enrichment_dem.py": "4b20ae55ca0c7c86b0853d3e199d240be37fcfba9dbea4f480fe0a70aed0de7a",
    "motif_enrichment_cistarget.py": "4c850d2a02090d7b1bde247dd9dd1333a7672e559fc54cdcdfef1cdc17c13776",
    "motif_enrichment_result.py": "592fbf855b39f14911f87bd97f128ecac1d92572f1fbfd21a739a153867ddc30",
}
DEM_FIELDS = ["Log2FC", "Adjusted_pval", "Mean_fg", "Mean_bg"]
CTX_FIELDS = ["NES", "AUC", "Rank_at_max"]
ANNOTATIONS = ["Direct_annot", "Orthology_annot"]


class Prerequisite(Exception):
    """Report an unavailable original runtime or required local asset."""


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", required=True, choices=["cistarget", "dem"])
    for name in ["sets", "database", "annotations", "tss"]:
        parser.add_argument("--" + name, required=name != "tss", type=Path)
    parser.add_argument("--collection")
    parser.add_argument("--target")
    parser.add_argument("--region-mode", choices=["all", "without-promoters"], default="all")
    parser.add_argument("--max-background", type=int, default=500)
    return parser.parse_args()


def load_runtime():
    try:
        package = metadata.distribution("pycistarget")
        if package.version != "1.0a2":
            raise Prerequisite("Supply the approved pycisTarget 1.0a2 environment with --python.")
        for name, digest in SOURCES.items():
            source = package.locate_file("pycistarget/" + name)
            if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest() != digest:
                raise Prerequisite("Restore the unchanged academic release at " + PIN + " (" + name + ").")
        import pandas as pd
        import pyranges as pr
        from pycistarget import motif_enrichment_cistarget as ctx, motif_enrichment_dem as dem, utils
    except (ImportError, metadata.PackageNotFoundError) as exc:
        raise Prerequisite("Install the licensed original and Python dependencies from ORIGINAL.md, then supply --python. " + str(exc)) from exc
    return pd, pr, ctx, dem, utils


def table(pd, path, required):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not set(required) <= set(df.columns) or df.empty:
        raise ValueError(f"Supply nonempty {path.name} with columns {', '.join(required)}.")
    if df[required].eq("").any().any():
        raise ValueError(f"Empty field in {path.name}.")
    return df


def coordinates(pd, series):
    if not series.str.fullmatch(r"[0-9]+").all():
        raise ValueError("Provide nonnegative integer BED coordinates.")
    return pd.to_numeric(series, errors="raise").astype("int64")


def prepare(o, pd, pr):
    if o.max_background < 1:
        raise ValueError("--max-background must be positive.")
    df = table(pd, o.sets, ["set", "chrom", "start", "end"])
    if "collection" not in df:
        df["collection"] = "default"
    collections = df["collection"].unique()
    if any(not name for name in collections):
        raise ValueError("Empty collection name in --sets.")
    if len(collections) > 1 and not o.collection:
        raise ValueError("Select one --collection to keep its backgrounds separate.")
    collection = o.collection or collections[0]
    df = df.loc[df["collection"] == collection].copy()
    if df.empty:
        raise ValueError("Unknown --collection " + collection)
    df["start"], df["end"] = coordinates(pd, df["start"]), coordinates(pd, df["end"])
    if not (df["end"] > df["start"]).all():
        raise ValueError("Require positive-width BED regions.")
    df = df.rename(columns={"chrom": "Chromosome", "start": "Start", "end": "End"})
    tss, promoters = None, None
    if o.tss:
        tx = table(pd, o.tss, ["chrom", "tss"])
        tss = pd.DataFrame({"Chromosome": tx["chrom"], "Start": coordinates(pd, tx["tss"])})
        promoters = pr.PyRanges(tss.assign(Start=tss.Start-500, End=tss.Start+500).drop_duplicates())
    if o.region_mode == "without-promoters" and promoters is None:
        raise ValueError("Supply --tss to exclude the ±500 bp promoter intervals.")
    sets = {}
    for name, group in df.groupby("set", sort=False):
        regions = pr.PyRanges(group[["Chromosome", "Start", "End"]].drop_duplicates())
        if o.region_mode == "without-promoters":
            regions = regions.overlap(promoters, invert=True)
        sets[name] = regions
    if o.target and o.target not in sets:
        raise ValueError("Unknown --target " + o.target)
    return collection, sets, tss


def run(o):
    for path in [o.sets, o.database, o.annotations, o.tss]:
        if path is not None and not path.is_file():
            raise Prerequisite("Supply the missing local input " + str(path) + " and run again.")
    pd, pr, ctx, dem, utils = load_runtime()
    collection, sets, tss = prepare(o, pd, pr)
    targets = [o.target] if o.target else list(sets)
    if o.method == "dem" and len(sets) < 2:
        raise ValueError("DEM requires at least two named sets in the selected collection.")
    # The original catches annotation exceptions internally. Validate the actual annotation
    # method first so an unusable local table cannot silently yield unannotated results.
    annotations = utils.load_motif_annotations("homo_sapiens", version="v10nr_clust", fname=str(o.annotations))
    if not set(ANNOTATIONS) <= set(annotations.columns):
        raise ValueError("Provide human v10nr_clust motif annotations covering direct and orthology columns.")
    db = (ctx.cisTargetDatabase(str(o.database), {name: sets[name] for name in targets})
          if o.method == "cistarget" else dem.DEMDatabase(str(o.database)))
    notices = []
    if o.method == "dem" and (tss is None or o.region_mode == "without-promoters"):
        notices.append("Unbalanced background selection in 1.0a2 may exceed --max-background. "
                       "See effective-regions.tsv. For the all-regions promoter-balanced analysis supply --tss.")
    with ExitStack() as files:
        def output(name, fields):
            handle = files.enter_context(open(name + ".tsv", "w", newline="", encoding="utf-8"))
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["collection", "set"] + fields)
            return writer
        summary = output("summary", ["method", "mode", "foreground", "background", "mapped_pairs", "motifs"])
        effective = output("effective-regions", ["group", "region_id"])
        mapping = output("mapping", ["Target", "Query"])
        stats = DEM_FIELDS if o.method == "dem" else CTX_FIELDS
        enriched = output("enrichment", ["motif"] + stats + ANNOTATIONS + ["database_hits", "region_set_hits"])
        hits = output("motif-hits", ["space", "motif", "region"])
        cistromes = output("cistromes", ["space", "cistrome", "region"])
        for target in targets:
            key = [collection, target]
            fg, bg = sets[target], None
            if len(fg) == 0:
                raise ValueError("No foreground remains for " + target + ". Review the regions and promoter mask.")
            common = dict(name=target, species="homo_sapiens", path_to_motif_annotations=str(o.annotations),
                          annotation_version="v10nr_clust", annotation_to_use=ANNOTATIONS)
            if o.method == "dem":
                other = [regions for name, regions in sets.items() if name != target and len(regions)]
                if not other:
                    raise ValueError("No background sets remain for " + target + ".")
                balanced = tss is not None and o.region_mode == "all"
                fg, bg = dem.get_foreground_and_background_regions(
                    [fg], other, max_bg_regions=o.max_background, genome_annotation=tss,
                    balance_number_of_promoters=balanced, promoter_space=500, seed=555)
                if not len(bg):
                    raise ValueError("No distinct background remains for " + target + ".")
                analysis = dem.DEM(fg, bg, adjpval_thr=0.05, log2fc_thr=0.5, mean_fg_thr=0.0,
                                   motif_hit_thr=3.0, **common)
                analysis.run(db)
            else:
                analysis = ctx.cisTarget(fg, auc_threshold=0.005, nes_threshold=3.0, rank_threshold=0.05, **common)
                analysis.run_ctx(db)
            for group, regions in [("foreground", fg), ("background", bg)]:
                if regions is not None:
                    effective.writerows(key + [group, v] for v in sorted(utils.coord_to_region_names(regions)))
            mapped = analysis.regions_to_db
            if mapped.empty:
                raise ValueError("No database intervals overlap " + target + ". Check the assembly and interval set.")
            mapping.writerows(key + [a, b] for a, b in mapped[["Target", "Query"]].itertuples(index=False, name=None))
            for motif, row in analysis.motif_enrichment.iterrows():
                values = [row.get(field, "") for field in stats + ANNOTATIONS]
                counts = [len(analysis.motif_hits[space].get(motif, [])) for space in ["Database", "Region_set"]]
                enriched.writerow(key + [motif] + ["" if pd.isna(x) else x for x in values] + counts)
            for obj, writer in [(analysis.motif_hits, hits), (analysis.cistromes, cistromes)]:
                for space, by_name in obj.items():
                    for name, members in sorted(by_name.items()):
                        writer.writerows(key + [space, name, region] for region in sorted(members))
            n = len(analysis.motif_enrichment)
            if n == 0:
                notices.append("No motifs passed the configured thresholds for " + target + ".")
            summary.writerow(key + [o.method, o.region_mode, len(fg), len(bg) if bg is not None else 0, len(mapped), n])
    info = dict(source_commit=PIN, source_sha256=SOURCES, python=sys.version.split()[0],
                packages={name: metadata.version(name) for name in ["pycistarget", "pyranges", "ctxcore", "pandas", "numpy", "numba", "pyarrow", "scipy"]},
                method=o.method, collection=collection, region_mode=o.region_mode,
                hash_seed=__import__("os").environ.get("PYTHONHASHSEED"), background_seed=555)
    if o.method == "cistarget":
        info["database_region_universe"] = int(db.total_regions)
    Path("runtime.json").write_text(json.dumps(info, indent=2) + "\n")
    if notices:
        Path("WARNINGS.md").write_text("# pycisTarget analysis notices\n\n" + "\n".join("- " + n for n in notices) + "\n")


if __name__ == "__main__":
    try:
        run(arguments())
    except Exception as exc:
        traceback.print_exc()
        action = str(exc)
        if not isinstance(exc, Prerequisite):
            action = (action or type(exc).__name__) + " Check original.log, local inputs, coordinates and thresholds."
        Path("diagnostic.txt").write_text(action + "\n")
        sys.exit(3 if isinstance(exc, Prerequisite) else 2)
