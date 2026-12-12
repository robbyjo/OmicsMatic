"""Prepare private direct-reference inputs or run unmodified pycisTarget outside the JAR."""
import argparse
import json
from pathlib import Path
import pandas as pd
import pyranges as pr
from pycistarget import utils
from pycistarget.motif_enrichment_dem import DEMDatabase, DEM, get_foreground_and_background_regions
from pycistarget.motif_enrichment_cistarget import cisTargetDatabase, cisTarget


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--method", choices=["prepare", "dem", "cistarget"], required=True)
    p.add_argument("--sets", type=Path, required=True)
    p.add_argument("--target", default="Topic1")
    p.add_argument("--collection", default="Topics")
    p.add_argument("--tss", type=Path)
    p.add_argument("--without-promoters", action="store_true")
    p.add_argument("--database", type=Path)
    p.add_argument("--annotations", type=Path)
    p.add_argument("--original-mapping", type=Path)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    data = pd.read_csv(args.sets, sep="\t")
    if "collection" in data:
        data = data[data.collection == args.collection]
    sets = {name:pr.PyRanges(g[["chrom","start","end"]].rename(
        columns={"chrom":"Chromosome","start":"Start","end":"End"}).drop_duplicates())
            for name,g in data.groupby("set",sort=False)}
    tx = None
    if args.tss:
        tx = pd.read_csv(args.tss, sep="\t").rename(columns={"chrom":"Chromosome","tss":"Start"})
    if args.without_promoters:
        promoters = pr.PyRanges(pd.DataFrame({"Chromosome":tx.Chromosome,"Start":tx.Start-500,"End":tx.Start+500}).drop_duplicates())
        sets = {name: group.overlap(promoters, invert=True) for name,group in sets.items()}
    fg = sets[args.target]
    if args.method in {"dem","prepare"}:
        fg,bg = get_foreground_and_background_regions([fg], [x for name,x in sets.items() if name!=args.target and len(x)],
                max_bg_regions=500, genome_annotation=tx, balance_number_of_promoters=tx is not None and not args.without_promoters,
                promoter_space=500, seed=555)
        for label,group in [("foreground",fg),("background",bg)]:
            ids = sorted(utils.coord_to_region_names(group))
            (args.output / (label+"-query.txt")).write_text("\n".join(ids)+"\n")
            if args.original_mapping:
                df = pd.read_csv(args.original_mapping,sep="\t").rename(columns={"query":"Target","database":"Query"})
                pair = df.loc[df.Target.isin(ids),["Target","Query"]]
                (args.output / (label+"-database.txt")).write_text("\n".join(sorted(set(pair.Query)))+"\n")
        if args.method=="prepare":
            return
    common = dict(name=args.target,species="homo_sapiens",path_to_motif_annotations=str(args.annotations),
        annotation_version="v10nr_clust", annotation_to_use=["Direct_annot","Orthology_annot"])
    if args.method=="cistarget":
        db = cisTargetDatabase(str(args.database),fg)
        result = cisTarget(fg,auc_threshold=.005,nes_threshold=3.,rank_threshold=.05,**common)
        result.run_ctx(db)
    else:
        db = DEMDatabase(str(args.database))
        result = DEM(fg,bg,adjpval_thr=.05,log2fc_thr=.5,mean_fg_thr=0.,motif_hit_thr=3.,**common)
        result.run(db)
    result.motif_enrichment.drop(columns=["Logo"],errors="ignore").to_csv(args.output/"enrichment.tsv",sep="\t",index_label="motif")
    result.regions_to_db[["Target","Query"]].to_csv(args.output/"mapping.tsv",sep="\t",index=False)
    for name, groups in [("motif-hits",result.motif_hits),("cistromes",result.cistromes)]:
        with (args.output/(name+".tsv")).open("w") as out:
            out.write("space\tkey\tregion\n")
            for space,by_name in groups.items():
                for key,members in sorted(by_name.items()):
                    for member in sorted(members):
                        out.write(f"{space}\t{key}\t{member}\n")


if __name__=="__main__":
    main()
