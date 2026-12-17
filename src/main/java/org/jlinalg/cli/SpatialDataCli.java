/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R045 slide analysis with an independent count and annotation check. */
final class SpatialDataCli {
    private SpatialDataCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    spatialdata expression --counts COUNTS.tsv --annotations TYPES.tsv --cell-type TYPE --out NEW
                    spatialdata slide --zarr SLIDE.zarr --annotations TYPES.tsv --cell-type TYPE --gene GENE
                                      --mode cell|nucleus --python EXE --out NEW [--dpi 300] [--timeout 3600]
                    Java expression input columns are cell_id, gene_count and total_count. Supply one gene.
                    Annotations use cellid and celltype. Join by the part of cell_id before the first hyphen.
                    Both modes support --duplicates error|first. Use first only to reproduce the authors' row order.
                    Slide requires the pinned SpatialData 0.1.2 environment and a prepared single-slide store.
                    Inspect WARNINGS.md. SKIP3 means restore prerequisites. FAIL2 means correct data or execution.
                    See docs/literature/spatialdata.md for inputs, coordinate conventions and validation limits.""");
            return 0;
        }
        try {
            var keys=switch (args[0]) {
                case "expression" -> Set.of("counts","annotations","cell-type","duplicates","out");
                case "slide" -> Set.of("zarr","annotations","cell-type","duplicates","gene","mode","python","dpi","timeout","out");
                default -> throw new IllegalArgumentException("Choose slide or expression");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("spatialdata",args[0],opts,out,err,
                    (dir,m,w) -> analyze(opts,args[0].equals("slide"),dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See spatialdata --help.");
            return 2;
        }
    }

    private record Cell(String id, String type, int count, int total, double observed, double displayed) {}

    private static String label(String text, String what) throws IOException {
        if (text.isBlank() || !text.equals(text.strip()) || text.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check empty or padded "+what);
        return text;
    }

    private static void analyze(Map<String,String> opts, boolean slide, Path dir,
                                Map<String,Object> m, List<String> warnings) throws Exception {
        String target=label(FollowupSupport.required(opts,"cell-type"),"target cell type");
        if (target.equals("NA")) throw new IOException("Choose an annotated cell type. NA means unassigned");
        String duplicates=opts.getOrDefault("duplicates","error");
        if (!Set.of("error","first").contains(duplicates)) throw new IOException("Choose --duplicates error or first");
        Pin annotations=input(opts,"annotations");
        var types=new LinkedHashMap<String,String>();
        int collisions=0;
        try (var r=open(annotations.path(),"cellid","celltype")) {
            for (var row:r) {
                if (!row.isConsistent()) throw new IOException("Check annotation row "+row.getRecordNumber());
                String id=label(field(row,"cellid"),"cellid");
                String type=label(field(row,"celltype"),"celltype");
                String old=types.putIfAbsent(id,type);
                if (old!=null && !old.equals(type)) {
                    if (!duplicates.equals("first")) throw new IOException("Conflicting annotations for "+id+
                            ". Restrict to one slide, or use --duplicates first to keep the first record");
                    collisions++;
                }
            }
        }
        if (types.isEmpty()) throw new IOException("No cell annotations");
        if (collisions>0) warnings.add("Ignored "+collisions+" conflicting later annotations. Verify slide identity and annotation order.");
        m.put("annotations_sha256",annotations.sha256());
        m.put("duplicate_policy",duplicates);
        m.put("cell_type",target);
        Path counts;
        Pin source=null;
        if (slide) counts=render(opts,dir,m,warnings,types,target);
        else {
            source=input(opts,"counts");
            counts=source.path();
            m.put("counts_sha256",source.sha256());
        }

        var cells=new ArrayList<Cell>();
        var seen=new HashSet<String>();
        int missing=0, selected=0, empty=0;
        try (var r=open(counts,"cell_id","gene_count","total_count")) {
            for (var row:r) {
                if (!row.isConsistent()) throw new IOException("Check counts row "+row.getRecordNumber());
                String id=label(field(row,"cell_id"),"cell_id");
                if (!seen.add(id)) throw new IOException("Repeated cell_id "+id);
                String prefix=label(id.split("-",2)[0],"identifier prefix");
                String type=types.getOrDefault(prefix,"NA");
                if (type.equals("NA")) missing++;
                if (target.equals(type)) selected++;
                int count=Integer.parseInt(field(row,"gene_count")), total=Integer.parseInt(field(row,"total_count"));
                if (count<0 || count>total) throw new IOException("Require 0 <= gene_count <= total_count for "+id);
                if (total==0) empty++;
                if (slide && !type.equals(field(row,"cell_type"))) throw new IOException("Annotation order mismatch for "+id);
                cells.add(new Cell(id,type,count,total,slide ? number(field(row,"logged"),"logged") : 0,
                        slide ? number(field(row,"masked"),"masked") : 0));
            }
        }
        if (source!=null) source.check();
        annotations.check();
        if (selected==0) throw new IOException("No selected cells. Check --cell-type and the cell ID prefixes");
        if (missing>0) warnings.add(missing+" cells have no assigned type. Their counts contribute to the normalization target and their displayed values are zero.");
        if (empty>0) warnings.add("Found "+empty+" zero-total cells. They are displayed as zero and excluded from the median.");
        int[] positive=cells.stream().mapToInt(Cell::total).filter(v -> v>0).sorted().toArray();
        if (positive.length==0) throw new IOException("At least one cell must contain a positive count");
        double median=(positive[(positive.length-1)/2]+(double)positive[positive.length/2])/2;
        double maxDiff=0;
        int expressed=0;
        try (var table=output(dir,"expression.tsv","cell_id","cell_type","gene_count","total_count","log1p_normalized","displayed")) {
            for (Cell c:cells) {
                double log=c.total==0 ? 0 : Math.log1p(c.count*median/c.total);
                double value=c.type.equals(target) ? log : 0;
                if (value>0) expressed++;
                if (slide) maxDiff=Math.max(maxDiff,Math.max(Math.abs(c.observed-log),Math.abs(c.displayed-value)));
                table.printRecord(c.id,c.type,c.count,c.total,log,value);
            }
        }
        if (maxDiff>1e-5) throw new IOException("Scanpy normalization differs from the independent count check. Verify raw counts");
        if (expressed==0) warnings.add("No positive signal in the selected cells. Check the gene, target and input counts.");
        if (slide) {
            m.put("maximum_scanpy_difference",maxDiff);
            FollowupSupport.removeTree(counts.getParent());
        }
        m.put("cells",cells.size());
        m.put("selected",selected);
        m.put("unassigned",missing);
        m.put("positive_median",median);
        m.put("expressing_selected",expressed);
    }

    private static String storeHash(Path root) throws IOException {
        if (!Files.isDirectory(root) || !Files.isRegularFile(root.resolve(".zgroup")))
            throw new VariantScoreAnalysis.Unavailable("Supply a local SpatialData Zarr v2 store with .zgroup");
        MessageDigest digest;
        try { digest=MessageDigest.getInstance("SHA-256"); }
        catch (java.security.NoSuchAlgorithmException ex) { throw new IllegalStateException(ex); }
        try (var paths=Files.walk(root)) {
            for (Path p:paths.sorted().toList()) {
                if (Files.isSymbolicLink(p)) throw new IOException("Supply a self-contained store without symbolic links");
                if (Files.isDirectory(p)) continue;
                if (!Files.isRegularFile(p)) throw new IOException("Unexpected store entry "+p.getFileName());
                String key=root.relativize(p).toString().replace(File.separatorChar,'/');
                digest.update(key.getBytes(StandardCharsets.UTF_8));
                digest.update((byte)0);
                digest.update(FollowupSupport.hash(p).getBytes(StandardCharsets.US_ASCII));
            }
        }
        return HexFormat.of().formatHex(digest.digest());
    }

    private static Path render(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w,
                               Map<String,String> types, String target) throws Exception {
        String gene=label(FollowupSupport.required(opts,"gene"),"gene");
        String mode=FollowupSupport.required(opts,"mode");
        if (!Set.of("cell","nucleus").contains(mode)) throw new IOException("Choose cell or nucleus for --mode");
        int timeout=positive(opts.getOrDefault("timeout","3600"),"timeout");
        int dpi=positive(opts.getOrDefault("dpi","300"),"dpi");
        if (dpi>1000) throw new IOException("Choose a resolution of at most 1000 dpi");
        if (!opts.containsKey("python") || !Files.isRegularFile(Path.of(opts.get("python"))))
            throw new VariantScoreAnalysis.Unavailable("Supply --python from the documented SpatialData 0.1.2 environment");
        Path python=Path.of(opts.get("python")).toAbsolutePath().normalize();
        Path store=Path.of(FollowupSupport.required(opts,"zarr")).toAbsolutePath().normalize();
        if (dir.toAbsolutePath().normalize().startsWith(store)) throw new IOException("Write results outside the input store");
        String hash=storeHash(store);
        Path stage=Files.createDirectory(dir.resolve("plot"));
        try (var r=output(stage,"types.tsv","cellid","celltype")) {
            for (var t:types.entrySet()) r.printRecord(t.getKey(),t.getValue());
        }
        Path script=Files.writeString(stage.resolve("plot.py"),SCRIPT);
        Path log=dir.resolve("runtime.log");
        m.put("store_sha256",hash);
        m.put("adapter_sha256",FollowupSupport.hash(script));
        m.put("engine","SpatialData 0.1.2, spatialdata-plot 0.2.2, Scanpy 1.9.3");
        m.put("gene",gene);
        m.put("mode",mode);
        if (mode.equals("nucleus")) w.add("Expression boundaries are magnified fivefold. Overlap and clipping are possible. Use locations.png for true positions.");
        m.put("dpi",dpi);
        int rc=process(List.of(python.toString(),"-I","-X","utf8","-B",script.toString(),store.toString(),
                target,gene,mode,Integer.toString(dpi)),log,stage,timeout);
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Check the pinned Python runtime and spatial store. "+diagnostic(log));
        if (rc!=0) throw new IOException("SpatialData failed. Check raw counts, cell boundaries and coordinates. "+diagnostic(log));
        if (!hash.equals(storeHash(store))) throw new IOException("Input store changed during plotting");
        long n=0;
        try (var r=open(stage.resolve("transcripts.tsv"),"x","y","feature_name")) {
            for (var row:r) {
                if (!gene.equals(field(row,"feature_name"))) throw new IOException("Unexpected transcript label");
                number(field(row,"x"),"x");
                number(field(row,"y"),"y");
                n++;
            }
        }
        if (n==0) w.add("No transcript points for the selected gene. Review feature names and the transcript layer.");
        m.put("transcripts",n);
        for (String file:List.of("expression.png","locations.png","transcripts.tsv")) {
            Path p=stage.resolve(file);
            if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Missing plot product "+file);
            Files.move(p,dir.resolve(file));
        }
        return stage.resolve("measurements.tsv");
    }

    private static final String SCRIPT = """
            import os
            import sys
            import csv
            from pathlib import Path
            from importlib.metadata import version, PackageNotFoundError

            os.environ.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(Path("mpl").resolve()),
                              NUMBA_CACHE_DIR=str(Path("numba").resolve()), USE_PYGEOS="0", NUMBA_NUM_THREADS="1")


            def check(ok, message):
                if not ok:
                    raise ValueError(message)


            def plot(store, target, gene, mode, dpi):
                for package, pin in (("spatialdata", "0.1.2"), ("spatialdata-plot", "0.2.2"), ("scanpy", "1.9.3")):
                    if version(package) != pin:
                        raise ImportError("Install " + package + "==" + pin)
                import spatialdata as sd
                import spatialdata_plot
                import scanpy as sc
                import numpy as np
                import pandas as pd
                import matplotlib.pyplot as plt
                from matplotlib.colors import LinearSegmentedColormap
                from matplotlib.lines import Line2D
                from scipy.sparse import issparse

                plt.rcParams["text.parse_math"] = False
                data = sd.read_zarr(store, selection=["shapes", "points", "tables"])
                layer = "cell_boundaries"
                if "table" not in data.tables or layer not in data.shapes or "transcripts" not in data.points:
                    raise ImportError("Restore table, cell_boundaries and transcripts layers for one slide")
                table = data.tables["table"]
                check("cell_id" in table.obs and not table.obs["cell_id"].isna().any(), "Expected cell_id values")
                ids = table.obs["cell_id"].astype(str)
                check(len(ids) and ids.is_unique and not ids.str.contains(r"[\\t\\n\\r]").any(), "Expected unique cell IDs")
                keys = table.uns["spatialdata_attrs"]
                instances = list(table.obs[keys["instance_key"]])
                boundaries = data.shapes[layer]
                check(len(instances) == len(set(instances)) == len(boundaries) and boundaries.index.is_unique
                      and set(instances) == set(boundaries.index), "Require one matching boundary per table instance")
                check(boundaries.is_valid.all() and not boundaries.is_empty.any()
                      and boundaries.geom_type.isin(["Polygon", "MultiPolygon"]).all(), "Supply valid boundary polygons")
                data.shapes[layer] = boundaries.loc[instances].copy()
                table.obs[keys["region_key"]] = pd.Categorical([layer]*len(ids))
                data.set_table_annotates_spatialelement("table", region=layer)
                with open("types.tsv", encoding="utf8", newline="") as f:
                    mapping = {r["cellid"]: r["celltype"] for r in csv.DictReader(f, delimiter="\\t")}
                typed = [mapping.get(x.split("-", 1)[0], "NA") for x in ids]
                check(target in typed, "Check target cell type and cell ID prefixes")
                check(table.var_names.is_unique and gene in table.var_names, "Check gene and unique variable names")
                idx = table.var_names.get_loc(gene)
                matrix = table.X
                values = matrix.data if issparse(matrix) else matrix
                check(np.all(np.isfinite(values)) and np.all(values >= 0) and np.all(values == np.floor(values)),
                      "Supply nonnegative integer raw counts")
                def column():
                    x = table.X[:, idx]
                    return (x.toarray() if issparse(x) else np.asarray(x)).ravel().copy()
                raw = column()
                totals = np.asarray(matrix.sum(axis=1, dtype=np.float64)).ravel()
                check(totals.max() > 0 and totals.max() <= 2147483647, "Check count totals")
                sc.pp.normalize_total(table)
                sc.pp.log1p(table)
                logged = column()
                masked = np.where(np.asarray(typed) == target, logged, 0)
                table.obs["gene_exp"] = masked
                table.obs["celltype"] = pd.Categorical(typed)
                with open("measurements.tsv", "x", encoding="utf8", newline="") as f:
                    writer = csv.writer(f, delimiter="\\t")
                    writer.writerow(["cell_id","cell_type","gene_count","total_count","logged","masked"])
                    writer.writerows(zip(ids, typed, raw.astype(int), totals.astype(int), logged, masked))

                points = data.transform_element_to_coordinate_system(data.points["transcripts"], "global")
                check("feature_name" in points.columns, "Expected transcript column feature_name")
                spots = points[points["feature_name"] == gene][["x","y","feature_name"]].compute()
                check(np.isfinite(spots[["x","y"]].values).all(), "Non-finite global transcript coordinate")
                spots.to_csv("transcripts.tsv", sep="\\t", index=False)
                top = plt.get_cmap("seismic")
                reds = LinearSegmentedColormap.from_list("red_half", top(np.linspace(0.5, 1, top.N)))
                # Keep transcript overlays away from the magnified nuclear polygons.
                axis = data.pl.render_shapes(layer, color="gene_exp", cmap=reds, scale=5 if mode == "nucleus" else 1,
                                             outline=True, outline_color="k", outline_width=0.01).pl.show(
                                                 coordinate_systems="global", figsize=(8,6), return_ax=True)
                axis.set_axis_off()
                axis.set_title(gene + "  ·  " + target + "  ·  " + mode, pad=12)
                axis.figure.savefig("expression.png", dpi=dpi, bbox_inches="tight")
                plt.close(axis.figure)

                geometry = data.transform_element_to_coordinate_system(data.shapes[layer], "global")
                check(list(geometry.index) == instances, "Transformation changed cell order")
                groups = sorted(set(typed))
                palette = {"AST":"#e1bc42", "END":"#9668b6", "EXC":"#c14446", "INH":"#298760",
                           "MIC":"#667484", "OLI":"#535197", "OPC":"#65b1d8", "NA":"#e0e5eb"}
                cmap = plt.get_cmap("tab20")
                color = {v:palette.get(v, cmap(i % 20)) for i,v in enumerate(groups)}
                fig, ax = plt.subplots(figsize=(9,6))
                geometry.plot(ax=ax, color=[color[v] for v in typed], linewidth=0.35, edgecolor="#506070")
                ax.scatter(spots.x, spots.y, marker="o", color="#141824", s=6, edgecolors="white", linewidths=.3, zorder=5)
                ax.set_aspect("equal")
                ax.invert_yaxis()
                ax.set_title("Transcript locations  /  " + gene, loc="left", fontsize=15, pad=14)
                ax.set_xlabel("Global x")
                ax.set_ylabel("Global y")
                handles = [Line2D([], [], marker="s", markersize=8, linestyle="", color=color[v], label=v) for v in groups]
                handles.append(Line2D([], [], marker="o", linestyle="", color="#141824", label=gene+" ("+str(len(spots))+")"))
                ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02,.5), frameon=False)
                fig.savefig("locations.png", dpi=dpi, bbox_inches="tight")
                plt.close(fig)


            if __name__ == "__main__":
                try:
                    plot(*sys.argv[1:5], int(sys.argv[5]))
                except (ImportError, PackageNotFoundError) as ex:
                    print("Missing prerequisite.", ex, file=sys.stderr)
                    sys.exit(3)
            """;
}
