/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.singlecell.ScanpyMarkerFilter;
import org.jlinalg.singlecell.ScanpyWilcoxon;
import org.jlinalg.singlecell.ScanpyWilcoxon.Result;
import org.jlinalg.singlecell.ScanpyWilcoxon.Scale;
import static org.jlinalg.cli.FollowupSupport.*;

final class ScanpyMarkerCli {
    private ScanpyMarkerCli() {}
    static final String HELP = """
            scanpy-tools wilcoxon --matrix EXPR --cells CELLS.tsv --out NEW
              Native Java marker ranking. Supply log1p expression, genes by cells.
              Dense TSV starts with gene then cell IDs. For coordinate Matrix Market
              supply --genes GENES.tsv (gene column), with cells in matrix column order.
              CELLS.tsv columns are cell and group. Change the latter with --group-by COLUMN.
              [--group LABEL] [--reference rest|LABEL] [--tie-correct true|false]
              [--correction benjamini-hochberg|bonferroni] [--rankby-abs true|false] [--top N]
              [--scale log1p|as-is] [--log-base NUMBER] [--mean-in-log-space true|false]
              Defaults are all targets vs rest, no tie correction, BH, signed descending,
              all genes, natural log1p and averaging in log space. as-is omits fold changes.
              Optional marker selection after ranking and --top, for log1p data only:
              --filter-markers scanpy [--min-in-group-fraction 0.25 --max-out-group-fraction 0.5
                --min-fold-change 1] compares to all other cells, without P filtering.
              --filter-markers cutoffs --min-fold-change NUMBER --max-p P --p-column adjusted|raw
                uses the ranked contrast. Both use strict bounds on log2 fold change and
                accept --compare-abs true|false (default false). See docs/literature/scanpy-marker-filter.md.
              Read WARNINGS.md. Cell-level markers cannot establish donor-level significance.
            """;
    private static final Set<String> KEYS = Set.of("matrix", "genes", "cells", "group-by", "group",
            "reference", "tie-correct", "correction", "rankby-abs", "top", "scale", "log-base",
            "mean-in-log-space", "filter-markers", "min-in-group-fraction", "max-out-group-fraction",
            "min-fold-change", "compare-abs", "max-p", "p-column", "out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, KEYS);
            return VariantScoreAnalysis.execute("scanpy-tools", "wilcoxon", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See scanpy-tools wilcoxon --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var matrix = AnalysisFileSupport.input(opts, "matrix");
        var cells = AnalysisFileSupport.input(opts, "cells");
        var genes = opts.containsKey("genes") ? AnalysisFileSupport.input(opts, "genes") : null;
        String column = opts.getOrDefault("group-by", "group");
        if (column.equals("cell") || column.isBlank()) throw new IOException("Specify a group column distinct from cell");
        var cellGroups = new LinkedHashMap<String,Integer>();
        var index = new LinkedHashMap<String,Integer>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var rows = AnalysisFileSupport.open(cells.path(), format, "cell", column)) {
            for (var row : rows) {
                String cell = AnalysisFileSupport.field(row, "cell");
                String label = AnalysisFileSupport.field(row, column);
                if (!label.equals(label.strip()) || label.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Remove surrounding whitespace or control characters in group labels");
                int group = index.computeIfAbsent(label, k -> index.size());
                if (cellGroups.putIfAbsent(cell, group) != null) throw new IOException("Duplicate cell " + cell);
            }
        }
        var labels = List.copyOf(index.keySet());
        int[] sizes = new int[labels.size()];
        for (int group : cellGroups.values()) sizes[group]++;
        String ref = opts.getOrDefault("reference", "rest");
        int reference = ref.equals("rest") ? ScanpyWilcoxon.REST : lookup(index, ref);
        int[] targets = opts.containsKey("group") ? new int[]{lookup(index, required(opts, "group"))}
                : IntStream.range(0, sizes.length).filter(i -> i != reference).toArray();
        boolean ties = bool(opts, "tie-correct", false);
        boolean absolute = bool(opts, "rankby-abs", false);
        int limit = integer(opts, "top", Integer.MAX_VALUE, 1, Integer.MAX_VALUE);
        boolean bonferroni = switch (opts.getOrDefault("correction", "benjamini-hochberg")) {
            case "benjamini-hochberg" -> false;
            case "bonferroni" -> true;
            default -> throw new IOException("Use --correction benjamini-hochberg or bonferroni");
        };
        Scale scale = switch (opts.getOrDefault("scale", "log1p")) {
            case "log1p" -> bool(opts, "mean-in-log-space", true) ? Scale.LOG_MEAN : Scale.LINEAR_MEAN;
            case "as-is" -> {
                if (opts.containsKey("log-base") || opts.containsKey("mean-in-log-space"))
                    throw new IOException("Remove log options for --scale as-is");
                yield Scale.AS_IS;
            }
            default -> throw new IOException("Use --scale log1p or as-is");
        };
        double base = number(opts, "log-base", Math.E);
        var method = new ScanpyWilcoxon(sizes, targets, reference, ties, scale, base);
        warnings.add("Cell-level marker ranking. Cells from one donor can be correlated. "
                + "Use a replicate-aware analysis for donor-level inference.");
        if (IntStream.of(targets).anyMatch(t -> sizes[t] <= 25 ||
                (reference < 0 ? cellGroups.size() - sizes[t] : sizes[reference]) <= 25))
            warnings.add("Small group or reference (at most 25 cells). Treat normal-approximation p-values with caution.");
        if (scale == Scale.AS_IS)
            warnings.add("logfoldchanges is NA for as-is input. Supply log1p values for fold changes.");
        var filter = ScanpyMarkerFilterCli.parse(opts, scale, manifest, warnings);
        // For a named reference Scanpy recomputes detection statistics against
        // the complement. Keep the pairwise ranks and reported statistics intact.
        boolean recompute = filter != null && filter.rule() == ScanpyMarkerFilter.Rule.DETECTION
                && reference != ScanpyWilcoxon.REST;
        var rest = recompute ? new ScanpyWilcoxon(sizes, targets, ScanpyWilcoxon.REST, false, Scale.LOG_MEAN, base) : null;
        var comparison = new ArrayList<Result[]>();
        if (recompute) warnings.add("Named reference applies to ranking only. See marker-filter.tsv for target-versus-rest values.");
        var names = new ArrayList<String>();
        var results = new ArrayList<Result[]>();
        ScanpyMarkerMatrix.read(matrix.path(), genes == null ? null : genes.path(), cellGroups, (gene, v, g) -> {
            names.add(gene);
            try {
                results.add(method.rank(v, g));
                if (rest != null) comparison.add(rest.rank(v, g));
            } catch (IllegalArgumentException e) {
                throw new IllegalArgumentException("Gene " + gene + ". " + e.getMessage(), e);
            }
        });
        matrix.check();
        cells.check();
        if (genes != null) genes.check();
        var hashes = new LinkedHashMap<String,String>();
        hashes.put("matrix", matrix.sha256());
        hashes.put("cells", cells.sha256());
        if (genes != null) hashes.put("genes", genes.sha256());
        manifest.put("marker_input_sha256", hashes);
        manifest.put("engine", "native-java-scanpy-wilcoxon");
        manifest.put("cells", cellGroups.size());
        manifest.put("genes_tested_per_target", results.size());
        manifest.put("group_sizes", IntStream.range(0, sizes.length)
                .mapToObj(i -> Map.of("label", labels.get(i), "size", sizes[i])).toList());
        manifest.put("reference", ref);
        manifest.put("tie_correct", ties);
        manifest.put("fold_change_mode", scale.name());
        manifest.put("correction", bonferroni ? "bonferroni" : "benjamini-hochberg");

        long constants = 0;
        boolean tied = false, split = false;
        int n = names.size(), keep = Math.min(limit, n);
        Path folder = Files.createDirectory(dir.resolve("results"));
        String[] header = {"group", "names", "scores", "logfoldchanges", "pvals", "pvals_adj",
                "pct_nz_group", "pct_nz_reference"};
        long accepted = 0;
        var selectedCounts = new LinkedHashMap<String,Integer>();
        try (var table = VariantScoreAnalysis.output(folder, "markers.tsv", header);
             var masked = filter == null ? null : VariantScoreAnalysis.output(folder, "filtered-markers.tsv", header);
             var selected = filter == null ? null : VariantScoreAnalysis.output(folder, "selected-markers.tsv", header);
             var audit = filter == null ? null : VariantScoreAnalysis.output(folder, "marker-filter.tsv",
                     "group", "rank", "gene", "selected", "reason", "filter_log2fc", "fraction_in",
                     "fraction_out", "filter_p")) {
            for (int j = 0; j < targets.length; j++) {
                String label = labels.get(targets[j]);
                double[] p = new double[n], key = new double[n];
                Integer[] order = new Integer[n];
                for (int i = 0; i < n; i++) {
                    Result r = results.get(i)[j];
                    if (r.constant()) constants++;
                    p[i] = r.p();
                    key[i] = absolute ? Math.abs(r.score()) : r.score();
                    order[i] = i;
                }
                double[] q = ScanpyWilcoxon.adjust(p, bonferroni);
                Arrays.sort(order, Comparator.<Integer>comparingDouble(i -> key[i]).reversed());
                if (keep < n && key[order[keep - 1]] == key[order[keep]]) split = true;
                int passed = 0;
                for (int k = 0; k < keep; k++) {
                    int i = order[k];
                    if (k > 0 && key[i] == key[order[k - 1]]) tied = true;
                    Result r = results.get(i)[j];
                    Object[] row = {label, names.get(i), (double)(float)r.score(),
                            scale == Scale.AS_IS ? "NA" : (double)(float)r.log2FoldChange(),
                            r.p(), q[i], r.fraction(), r.referenceFraction()};
                    table.printRecord(row);
                    if (filter != null) {
                        var d = filter.evaluate(r, q[i], recompute ? comparison.get(i)[j] : null);
                        audit.printRecord(label, k + 1, names.get(i), d.selected(), d.reason(), d.log2FoldChange(),
                                d.inFraction(), d.outFraction(), Double.isNaN(d.p()) ? "NA" : d.p());
                        if (d.selected()) {
                            selected.printRecord(row);
                            passed++;
                        } else {
                            row[1] = "";
                        }
                        masked.printRecord(row);
                    }
                }
                if (filter != null) {
                    selectedCounts.put(label, passed);
                    accepted += passed;
                    if (passed == 0) warnings.add("No markers passed for group " + label
                            + ". Check marker-filter.tsv before downstream analysis.");
                }
            }
        }
        if (filter != null) {
            manifest.put("selected_rows", accepted);
            manifest.put("selected_by_group", selectedCounts);
            if (keep < n) warnings.add("Marker filtering follows --top. Omit --top to screen every tested gene.");
        }
        if (constants > 0) warnings.add(constants + " constant gene contrasts received score 0 and p-value 1.");
        if (tied || split) warnings.add("Equal ranking scores retain input gene order. Scanpy may order ties differently.");
        if (split) warnings.add("--top cuts through a tie. Omit --top to inspect all tied genes.");
        manifest.put("reported_rows", (long) keep * targets.length);
    }

    private static int lookup(Map<String,Integer> index, String name) throws IOException {
        Integer i = index.get(name);
        if (i == null) throw new IOException("Unknown group label " + name);
        return i;
    }
}
