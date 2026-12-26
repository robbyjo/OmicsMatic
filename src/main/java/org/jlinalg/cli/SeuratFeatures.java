/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.sequence.SeuratIntegrationFeatures;
import org.jlinalg.sequence.SeuratVariableFeatures;
import org.jlinalg.sequence.SparseCounts;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Variable genes and integration features from individual sparse RNA count layers or supplied ranks. */
final class SeuratFeatures {
    private SeuratFeatures() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        boolean vst = op.equals("vst");
        var options = FollowupSupport.options(args, vst
                ? Set.of("matrix", "genes", "cells", "feature-type", "seurat-version", "nfeatures", "span", "clip", "rscript", "timeout", "out")
                : Set.of("datasets", "nfeatures", "out"));
        return VariantScoreAnalysis.execute("seurat-groups", op, options, out, err, (dir, meta, warnings) -> {
            int take = FollowupSupport.integer(options, "nfeatures", 2000, 1, Integer.MAX_VALUE);
            meta.put("profile", "Seurat " + options.getOrDefault("seurat-version", "5.6.0"));
            meta.put("nfeatures", take);
            if (vst) vst(options, dir, take, meta, warnings);
            else integrate(options, dir, take, meta, warnings);
        });
    }

    private static void vst(Map<String,String> options, Path dir, int take, Map<String,Object> meta,
                            List<String> warnings) throws IOException {
        var profile = profile(options.getOrDefault("seurat-version","5.6.0"));
        var trend = trend(options, dir, meta, warnings);
        Pin matrix = AnalysisFileSupport.input(options, "matrix");
        Pin genes = AnalysisFileSupport.input(options, "genes");
        Pin cells = AnalysisFileSupport.input(options, "cells");
        meta.put("matrix_sha256", matrix.sha256());
        meta.put("genes_sha256", genes.sha256());
        meta.put("cells_sha256", cells.sha256());
        String type = options.get("feature-type");
        if (type != null && type.isBlank()) throw new IOException("Specify an exact feature type or omit --feature-type");
        var canonical = dir.resolve("canonical");
        var counts = SparseCounts.canonicalize(matrix.path(), genes.path(), cells.path(), canonical,
                SparseCounts.Kind.RAW_UMI, type, 500_000, true);
        matrix.check();
        genes.check();
        cells.check();
        if (type != null && counts.features().stream().anyMatch(f -> f.type().isEmpty()))
            throw new IOException("Supply feature types in column three before applying --feature-type");
        if (counts.features().stream().map(SparseCounts.Feature::type).distinct().count() > 1)
            throw new IOException("Mixed modalities. Select the RNA rows with --feature-type");
        if (counts.outputEntries() > 100_000_000L)
            throw new IOException("More than 100 million stored values. Run each original dataset separately");
        int n = counts.cells().size(), p = counts.features().size();
        double span = FollowupSupport.number(options, "span", 0.3);
        double clip = "auto".equals(options.getOrDefault("clip", "auto")) ? Math.sqrt(n)
                : FollowupSupport.number(options, "clip", Math.sqrt(n));
        int[] pointers = new int[n+1], rows = new int[(int)counts.outputEntries()];
        double[] values = new double[rows.length];
        // Canonical output has two header lines, dimensions, then one-based cell-major coordinates.
        try (var in = Files.newBufferedReader(canonical.resolve("matrix.mtx"))) {
            in.readLine();
            in.readLine();
            if (!(p + " " + n + " " + rows.length).equals(in.readLine()))
                throw new IOException("Check canonical count dimensions");
            for (int i = 0; i < rows.length; i++) {
                String s = in.readLine();
                if (s == null) throw new IOException("Truncated canonical counts");
                int a = s.indexOf(' '), b = s.indexOf(' ', a + 1);
                rows[i] = Integer.parseInt(s, 0, a, 10) - 1;
                pointers[Integer.parseInt(s, a + 1, b, 10)]++;
                values[i] = Long.parseLong(s, b + 1, s.length(), 10);
            }
            if (in.readLine() != null) throw new IOException("Extra canonical counts");
        }
        FollowupSupport.removeTree(canonical);
        for (int j = 1; j <= n; j++) pointers[j] += pointers[j-1];
        fit(dir, counts.features().stream().map(SparseCounts.Feature::id).toList(),
                pointers, rows, values, take, span, clip, trend, profile, meta, warnings);
        meta.put("duplicate_coordinates", counts.selectedInputEntries() - counts.outputEntries());
        meta.put("excluded_features", counts.excludedFeatures());
        if (type != null) meta.put("feature_type", type);
        if (counts.selectedInputEntries() != counts.outputEntries())
            warnings.add("Duplicate coordinates were summed. Confirm that the input was exported as additive counts.");
        long empty = Arrays.stream(counts.detectedGenes()).filter(i -> i == 0).count();
        if (empty > 0) warnings.add("Retained " + empty + " empty cells. Confirm cell filtering before comparing ranks.");
    }

    static SeuratVariableFeatures.Profile profile(String value) throws IOException {
        return switch (value) {
            case "5.1.0" -> SeuratVariableFeatures.Profile.SEURAT_5_1_0;
            case "5.6.0" -> SeuratVariableFeatures.Profile.SEURAT_5_6_0;
            default -> throw new IOException("Use --seurat-version 5.1.0 or 5.6.0");
        };
    }

    static SeuratVariableFeatures.Trend trend(Map<String,String> options, Path dir,
            Map<String,Object> meta, List<String> warnings) throws IOException {
        if (options.containsKey("rscript")) return SeuratTrend.from(options, dir, meta, warnings);
        if (options.containsKey("timeout")) throw new IOException("--timeout requires --rscript");
        return null;
    }

    static SeuratVariableFeatures.Result fit(Path dir, List<String> ids, int[] pointers, int[] rows, double[] values,
            int take, double span, double clip, SeuratVariableFeatures.Trend trend, SeuratVariableFeatures.Profile profile,
            Map<String,Object> meta, List<String> warnings) throws IOException {
        int p = ids.size(), n = pointers.length-1;
        var result = SeuratVariableFeatures.fit(p, pointers, rows, values, take, span, clip, trend, profile);
        String[] selected = new String[Math.min(p, take)];
        try (var table = output(dir, "statistics.tsv", "feature", "mean", "variance", "variance_expected",
                "variance_standardized", "rank")) {
            for (int i = 0; i < p; i++) {
                String id = ids.get(i);
                var row = result.features().get(i);
                table.printRecord(id, row.mean(), row.variance(), row.expected(), row.standardized(),
                        row.rank() == 0 ? "NA" : row.rank());
                if (row.rank() > 0) selected[row.rank()-1] = id;
            }
        }
        writeSelection(dir, Arrays.asList(selected));
        meta.put("genes", p);
        meta.put("cells", n);
        meta.put("span", span);
        meta.put("clip", clip);
        meta.put("nonconstant_genes", result.nonconstant());
        meta.put("recomputed_rows", result.recomputed());
        meta.put("trend", trend == null ? "Java interpolated LOESS" : "R stats::loess");
        if (trend == null) {
            meta.put("singular_local_fits", result.singularFits());
            warnings.add("RANK SENSITIVITY. Small LOESS differences can change tied ranks and selection."
                    + " For Seurat comparisons rerun with --rscript PATH using the same R build as the reference.");
        }
        meta.put("selected", selected.length);
        if (take > result.nonconstant())
            warnings.add("Requested more features than varying rows. Inspect constant rows and reduce --nfeatures if needed.");
        if (result.singularFits() > 0)
            warnings.add("SINGULAR LOESS. " + result.singularFits() + " local fits lacked independent predictors."
                    + " R may retain unstable coefficients. Check tied means and compare the ranks with Seurat before use.");
        return result;
    }

    private static void writeSelection(Path dir, List<String> features) throws IOException {
        try (var selected = output(dir, "features.tsv", "feature", "rank")) {
            int position = 0;
            for (String gene : features) selected.printRecord(gene, ++position);
        }
    }

    private static Map<String,Integer> readRanks(Pin pin) throws IOException {
        var rows = new LinkedHashMap<String,Integer>();
        try (var table = AnalysisFileSupport.open(pin.path(), "feature", "rank")) {
            for (var record : table) {
                if (!record.isConsistent()) throw new IOException("Malformed ranking at row " + record.getRecordNumber());
                String key = record.get("feature"), text = record.get("rank");
                int rank = text.equals("NA") ? 0 : AnalysisFileSupport.positive(text, "rank");
                if (rows.putIfAbsent(key, rank) != null) throw new IOException("Duplicate feature ID in ranking");
            }
        }
        pin.check();
        return rows;
    }

    private static void integrate(Map<String,String> options, Path dir, int take, Map<String,Object> meta,
                                  List<String> warnings) throws IOException {
        Pin list = AnalysisFileSupport.input(options, "datasets");
        var datasets = new ArrayList<Map<String,Integer>>();
        var hashes = new LinkedHashMap<String,String>();
        var paths = new HashSet<Path>();
        try (var table = AnalysisFileSupport.open(list.path(), "dataset", "statistics")) {
            for (var record : table) {
                if (!record.isConsistent()) throw new IOException("Check dataset record " + record.getRecordNumber());
                String name = record.get("dataset"), file = record.get("statistics");
                if (name.isBlank() || !name.equals(name.strip()) || hashes.containsKey(name) || file.isBlank())
                    throw new IOException("Use distinct dataset names and a statistics file per dataset");
                Pin pin = Pin.read(list.path().resolveSibling(file).normalize());
                if (!paths.add(pin.path().toRealPath())) throw new IOException("Duplicate ranking path in --datasets");
                hashes.put(name, pin.sha256());
                datasets.add(readRanks(pin));
            }
        }
        list.check();
        if (datasets.size() < 2) throw new IOException("Provide at least two datasets for integration");
        meta.put("datasets_sha256", list.sha256());
        meta.put("statistics_sha256", hashes);
        panel(datasets, take, dir, meta, warnings);
    }

    static void panel(List<Map<String,Integer>> datasets, int take, Path dir, Map<String,Object> meta,
                      List<String> warnings) throws IOException {
        var ranked = SeuratIntegrationFeatures.select(datasets, take);
        List<String> selected = new ArrayList<>();
        int excluded = 0;
        try (var table = output(dir, "candidates.tsv", "feature", "measured", "variable", "median_rank", "rank", "status")) {
            for (var row : ranked) {
                boolean absent = row.measured() < datasets.size();
                if (absent) excluded++;
                if (row.rank() > 0) selected.add(row.feature());
                table.printRecord(row.feature(), row.measured(), row.variable(), row.medianRank(),
                        row.rank() == 0 ? "NA" : row.rank(), absent ? "NOT_SHARED" : row.rank() > 0 ? "SELECTED" : "BELOW_CUTOFF");
            }
        }
        writeSelection(dir, selected);
        meta.put("datasets", datasets.size());
        meta.put("not_shared", excluded);
        meta.put("selected", selected.size());
        meta.put("collation", "C (UTF-8)");
        if (excluded > 0)
            warnings.add(excluded + " variable features are absent from at least one dataset. Supply complete statistics.tsv"
                    + " files including unselected rows and check identifiers across datasets.");
        if (selected.size() < take)
            warnings.add("Fewer shared candidates than requested. Check assay membership and --nfeatures.");
    }
}
