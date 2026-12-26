/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Native grouped RNA summaries on an explicit matrix and supplied cell annotations. */
final class SeuratGroupsCli {
    private SeuratGroupsCli() {}

    private static final String HELP = """
            seurat-groups qc --samples LIST.tsv --spike-ins include|exclude --out NEW
              Choose --profile r053 or supply --min-features N --min-counts N --max-counts N --max-percent-mt P.
              [--mito-prefix MT-] uses case-sensitive symbols. Limits are inclusive. Zero depth fails.
              Tab-separated dataset,file rows for dense gene-by-cell counts, or dataset,file,genes,cells
              for sorted Matrix Market with headerless feature and barcode files. Relative to LIST.tsv.
              Review WARNINGS.md, cell-qc.tsv and sample-qc.tsv. Each retained.tsv entry has raw counts.
              See docs/literature/seurat-groups/qc.md for the ERCC- sensitivity and study limitations.
            seurat-groups pca --scaled CELLS.tsv (--dims N | --components 1,2,4) --out NEW
              [--features PANEL.tsv] [--method exact|uncentered] for variance-weighted cell scores.
              Use scaled.tsv or SCT scale-data.tsv with cell followed by feature columns.
              Exact recenters the scaled layer. Uncentered uses full SVD on the supplied values.
              Pass scores.tsv to cell-embed --method umap --engine java --matrix.
              Review features.tsv, variance.tsv and docs/literature/seurat-groups/pca.md.
            seurat-groups scale (--expression CELLS.tsv | --matrix X.mtx --genes GENES --cells CELLS) --out NEW
              [--features GENE_LIST.tsv] [--normalize none|log] [--scale-factor 10000] [--feature-type TYPE]
              [--metadata META.tsv --regress S.Score,G2M.Score,batch --factors batch] [--split-by group]
              [--center true] [--scale true] [--scale-max 10|Inf] [--use-umi false]
              ScaleData linear fit, cells in rows. Review models.tsv, statistics.tsv and WARNINGS.md.
              See docs/literature/seurat-groups/scale.md for input layers and split alignment.
            seurat-groups integrate-many --datasets LIST.tsv --out NEW
              Use unique cells in a dataset,file manifest. Default log requires LogNormalize.
              [--normalization log|sct] [--reduction rpca|cca] [--reference-index N]
              SCT uses signed residual TSVs or residuals.mtx export directories.
              Use --panel-only true with --features to select and order the SCT columns.
              SCT CCA uses --k-filter 200 (0 disables) and --max-features 200.
              A fixed one-based reference replaces the tree. Map each query independently.
              [--features FEATURES.tsv] [--dims 30] [--k-anchor 5] [--k-score 30] [--l2 true]
              [--tree TREE.tsv] [--preserve-order false] [--k-weight 100] [--sd-weight 1]
              Optional --anchors PAIRS.tsv supplies forward cell1,cell2,score rows.
              Replay --neighbors RANKS.tsv with --reference-index or --tree and --preserve-order true.
              SCT also writes scale-data.tsv with centered, upper-clipped residuals.
              Inspect steps.tsv, weights.tsv and WARNINGS.md. See docs/literature/seurat-multi.md.
            seurat-groups integrate --reference REF.tsv --query QUERY.tsv --out NEW
              Use two LogNormalize matrices with cell then identical ordered gene columns.
              [--features FEATURES.tsv] [--dims 30] [--k-anchor 5] [--k-score 30] [--l2 true]
              Use --anchors PAIRS.tsv --weight-space PCS.tsv to replay scored pairs instead.
              [--neighbors RANKS.tsv] [--k-weight 100] [--sd-weight 1]
              See docs/literature/seurat-integration.md for PCA and search assumptions.
            seurat-groups transfer --query QUERY.tsv --labels LABELS.tsv --out NEW
              Use --reference REF.tsv [--k-anchor 5] [--k-score 30] [--l2 true] for mutual anchors
              or --anchors ANCHORS.tsv for scored reference_cell, query_cell, score rows.
              Supply cell then shared coordinates for each embedding, and cell then label for labels.
              To project expression instead use --reference REF --query Q --features PANEL.tsv
              --projection sct|log [--dims 30 | --components 1,2,4] [--pca gram|exact|saved].
              SCT accepts signed residuals. For query UMI counts add --sct-model MODEL.tsv --depths TOTALS.tsv.
              Saved PCA needs --reference-pcs PCS.tsv --loadings LOADINGS.tsv. Use matching feature order.
              [--neighbors RANKS.tsv] [--values VALUES.tsv] [--k-weight 50] [--sd-weight 1]
              [--minimum-score P --comparison ge|gt] writes separate score decisions.
              See docs/literature/seurat-transfer.md for reference order, distances and tie handling.
            seurat-groups vst-batch --datasets retained.tsv --seurat-version 5.1.0|5.6.0 --out NEW
              Supply sorted sparse counts from QC for at least two samples. Use --nfeatures 2000 per
              dataset and --integration-features 2000 for the panel. Optional --span, --clip, --rscript
              and --timeout as for vst. Review sample-summary.tsv, rankings.tsv and candidates.tsv.
              See docs/literature/seurat-groups/vst-batch.md for version and LOESS assumptions.
            seurat-groups vst --matrix COUNTS.mtx --genes FEATURES.tsv --cells BARCODES.tsv --out NEW
              [--seurat-version 5.6.0|5.1.0] [--nfeatures 2000] [--span 0.3] [--clip auto] [--feature-type "Gene Expression"]
              [--rscript PATH [--timeout 600]] for the R stats::loess trend instead of Java LOESS.
              Use raw sparse RNA counts and headerless feature and barcode files.
            seurat-groups integration-features --datasets LIST.tsv [--nfeatures 2000] --out NEW
              Supply dataset and statistics columns. Preserve unselected genes with rank NA.
              See docs/literature/seurat-groups/features.md for assumptions, tie behavior and limits.
            seurat-groups aggregate|average|dotplot|heatmap --matrix FILE --cells META.tsv
              --group-by FIELD[,FIELD...] --out NEW [--genes GENES.tsv]
              [--features SUBSET.tsv] [--levels ORDER.tsv]
            Matrix TSV has gene followed by unique cell names. For Matrix Market supply
            --genes with a gene column in row order and --cells in matrix column order.
            Use column-sorted general coordinate entries, one per gene-cell pair.
            Metadata needs cell and the grouping fields. Use .gz for compressed files.
            SUBSET lists gene in output order. ORDER lists field and level in factor order.
            Default levels use UTF-8 byte order. Preserve the source levels for numeric IDs.
            aggregate   Sum raw counts within observed groups. No minimum cell count.
              [--liver-filter true] with --group-by cell_type,donor also applies the P187
              rule (10 counts in at least 10 donors per cell type, excluding B cells).
            average     [--layer data|counts|scale.data] data (default) is log-normalized.
              Undo log1p before averaging. Other layers are averaged as supplied.
            dotplot     Supply log-normalized data and one grouping field.
              [--scale true] [--col-min -2.5] [--col-max 2.5] [--dot-min 0]
              [--dot-scale 6] [--scale-by radius|size] [--scale-min PCT] [--scale-max PCT]
              dot-min is a fraction. Size limits are percentages. See dots.tsv and dotplot.svg.
            heatmap     --profile heart|positional|granular --markers FILE
              Supply one grouping field and the log-normalized data layer. Select cells first.
              For heart supply gene in display order. Set --levels to the panel column order.
              For accessibility use gene, cluster, p_val_adj, avg_log2FC in source row order.
              Check memberships.tsv before using atlas plots. See docs/literature/seurat-groups/heatmap.md.
            wnn         --first A.tsv --second B.tsv --out NEW
              Paired embeddings with cell in column one. Each later column is one component.
              [--first-dims 1:30] [--second-dims 1:18] [--k 20] [--range 200]
              [--l2 true] [--smooth false] [--sd-scale 1] [--prune 0.06666666666666667]
              [--first-knn A-knn.tsv --second-knn B-knn.tsv] for supplied search results.
              Check weights.tsv, neighbors.tsv, wknn.tsv and wsnn.tsv. See docs/literature/seurat-groups/wnn.md.
            Check groups.tsv, manifest.yaml and WARNINGS.md before interpretation.
            SKIP3. Restore the missing file. FAIL2. Correct input or options and retry with a new output.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("-h")
                || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            if (op.equals("vst-batch")) return SeuratVstBatch.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("vst") || op.equals("integration-features"))
                return SeuratFeatures.run(op, Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("qc")) return SeuratQc.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("pca")) return SeuratPcaCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("scale")) return SeuratScaleCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("integrate-many")) return SeuratMultiCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("integrate")) return SeuratIntegrate.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("transfer")) return SeuratTransfer.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            if (op.equals("wnn")) return SeuratWnn.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            var allowed = new HashSet<>(List.of("matrix", "genes", "cells", "features", "group-by", "levels", "out"));
            switch (op) {
                case "aggregate" -> allowed.add("liver-filter");
                case "average" -> allowed.add("layer");
                case "heatmap" -> {
                    allowed.remove("features");
                    allowed.addAll(List.of("profile", "markers"));
                }
                case "dotplot" -> allowed.addAll(List.of("scale", "col-min", "col-max",
                        "dot-min", "dot-scale", "scale-by", "scale-min", "scale-max"));
                default -> throw new IllegalArgumentException("Choose qc, scale, pca, vst, vst-batch, integration-features, aggregate, average, dotplot, heatmap, wnn, transfer, integrate or integrate-many");
            }
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("seurat-groups", op, options, out, err, (dir, manifest, warnings) -> {
                String by = FollowupSupport.required(options, "group-by");
                boolean liver = FollowupSupport.bool(options, "liver-filter", false);
                if (liver && !by.equals("cell_type,donor"))
                    throw new IOException("Use --group-by cell_type,donor for the P187 liver filter");
                String layer = options.getOrDefault("layer", op.equals("aggregate") ? "counts" : "data");
                if (!Set.of("counts", "data", "scale.data").contains(layer))
                    throw new IOException("Choose --layer counts, data or scale.data");
                boolean dots = op.equals("dotplot"), heatmap = op.equals("heatmap");
                if (heatmap && by.contains(",")) throw new IOException("Supply one grouping field for a heatmap");
                var plot = dots ? plotOptions(options) : null;
                if (dots) SeuratDotPlot.checkOptions(plot);
                var pins = new LinkedHashMap<String,Pin>();
                var hashes = new LinkedHashMap<String,String>();
                for (String key : List.of("matrix", "cells", "genes", "features", "levels", "markers")) {
                    if (key.equals("matrix") || key.equals("cells") || (heatmap && key.equals("markers")) || options.containsKey(key)) {
                        Pin pin = AnalysisFileSupport.input(options, key);
                        hashes.put(key, pin.sha256());
                        pins.put(key, pin);
                    }
                }
                manifest.put("input_sha256", hashes);
                manifest.put("layer", layer);
                manifest.put("matrix_format", pins.containsKey("genes") ? "Matrix Market" : "TSV");
                var groups = SeuratGrouping.read(pins.get("cells"), by, pins.get("levels"), dots || heatmap, warnings);
                manifest.put("grouping_fields", groups.fields());
                manifest.put("group_count", groups.names().size());
                manifest.put("input_cells", groups.cells().size());
                manifest.put("included_cells", Arrays.stream(groups.sizes()).sum());
                var result = new SeuratGroupMatrix(groups, op, layer);
                SeuratHeatmap panel = heatmap ? SeuratHeatmap.select(dir, groups, pins.get("markers"),
                        FollowupSupport.required(options, "profile"), manifest, warnings) : null;
                result.read(pins.get("matrix"), pins.get("genes"),
                        heatmap ? panel.features() : pins.get("features"), manifest, warnings);
                for (var pin : pins.values()) pin.check();
                groups.write(dir);
                if (dots) {
                    SeuratDotPlot.write(dir, result.genes, groups.names(), result.values.toArray(double[][]::new),
                            result.detected.toArray(double[][]::new), plot, warnings);
                } else {
                    writeMatrix(dir, groups, result, op.equals("aggregate") ? "counts.tsv" : "averages.tsv");
                    if (heatmap) panel.write(dir, groups.names(), result, manifest, warnings);
                    if (liver) filter(dir, groups, result, manifest, warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See seurat-groups --help.");
            return 2;
        }
    }

    private static SeuratDotPlot.Options plotOptions(Map<String,String> options) {
        String scaleBy = options.getOrDefault("scale-by", "radius");
        if (!Set.of("radius", "size").contains(scaleBy))
            throw new IllegalArgumentException("Choose --scale-by radius or size");
        return new SeuratDotPlot.Options(FollowupSupport.bool(options, "scale", true),
                FollowupSupport.number(options, "dot-min", 0), FollowupSupport.number(options, "col-min", -2.5),
                FollowupSupport.number(options, "col-max", 2.5), FollowupSupport.number(options, "dot-scale", 6),
                scaleBy.equals("radius"), options.containsKey("scale-min") ? FollowupSupport.number(options, "scale-min", 0) : Double.NaN,
                options.containsKey("scale-max") ? FollowupSupport.number(options, "scale-max", 0) : Double.NaN);
    }

    private static void writeMatrix(Path dir, SeuratGrouping groups, SeuratGroupMatrix matrix, String file)
            throws IOException {
        var header = new ArrayList<>(List.of("gene"));
        header.addAll(groups.names());
        try (var table = VariantScoreAnalysis.output(dir, file, header.toArray(String[]::new))) {
            var row = new Object[header.size()];
            for (int i = 0; i < matrix.genes.size(); i++) {
                row[0] = matrix.genes.get(i);
                double[] x = matrix.values.get(i);
                for (int g = 0; g < x.length; g++) row[g + 1] = x[g];
                table.printRecord(row);
            }
        }
    }

    /** P187 filters each cell type independently. Small observed donor groups still contribute. */
    private static void filter(Path dir, SeuratGrouping groups, SeuratGroupMatrix matrix,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        var retained = Set.of("Hepatocytes", "LSEC", "Mesenchymal", "Kupffer", "NK-T", "Cholangiocytes");
        var types = new LinkedHashMap<String,List<Integer>>();
        int excluded = 0;
        for (int g = 0; g < groups.keys().size(); g++) {
            String type = groups.keys().get(g).get(0);
            if (type.equals("B cells")) {
                excluded += groups.sizes()[g];
                continue;
            }
            if (!retained.contains(type))
                throw new IOException("Unrecognized P187 liver annotation " + type + ". Check the published labels or omit --liver-filter");
            types.computeIfAbsent(type, unused -> new ArrayList<>()).add(g);
        }
        if (types.isEmpty()) throw new IOException("Supply at least one retained P187 liver cell type");
        if (types.size() < retained.size())
            warnings.add("WARNING. Partial P187 panel. Check cell_type in groups.tsv before interpreting the subset.");
        manifest.put("excluded_b_cells", excluded);
        var totals = new LinkedHashMap<String,Integer>();
        try (var audit = VariantScoreAnalysis.output(dir, "eligibility.tsv", "cell_type", "gene", "donors_ge10", "keep");
             var output = VariantScoreAnalysis.output(dir, "filtered.tsv", "cell_type", "gene", "donor", "count")) {
            for (var entry : types.entrySet()) {
                String type = entry.getKey();
                int kept = 0;
                for (int i = 0; i < matrix.genes.size(); i++) {
                    double[] counts = matrix.values.get(i);
                    String gene = matrix.genes.get(i);
                    int adequate = 0;
                    for (int g : entry.getValue()) if (counts[g] >= 10) adequate++;
                    audit.printRecord(type, gene, adequate, adequate >= 10);
                    if (adequate < 10) continue;
                    kept++;
                    for (int g : entry.getValue())
                        output.printRecord(type, gene, groups.keys().get(g).get(1), counts[g]);
                }
                totals.put(type, kept);
                if (kept == 0) warnings.add("WARNING. No eligible genes in " + type
                        + ". Check donor coverage and the count layer before downstream analysis.");
            }
        }
        manifest.put("retained_genes_by_cell_type", totals);
    }
}
