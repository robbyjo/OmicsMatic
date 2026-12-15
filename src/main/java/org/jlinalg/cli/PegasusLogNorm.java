/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.sequence.SparseCounts;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Sparse, raw-UMI counterpart to Pegasus 1.7.0 identify_robust_genes and log_norm. */
final class PegasusLogNorm {
    static final String HELP = """
            pegasus log-norm --matrix FILE.mtx[.gz] --features FILE.tsv[.gz] --barcodes FILE.tsv[.gz] --out NEW
              [--percent-cells 0.05] [--norm-count 100000]
            Normalize a genes-by-cells raw count matrix by its robust-gene totals, then apply log1p.
            Input files follow 10x conventions. For typed features, select Gene Expression.
            """;
    private static final Set<String> OPTIONS = Set.of("matrix", "features", "barcodes", "percent-cells", "norm-count", "out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("Pegasus", "log-norm", options, out, err,
                    (work, manifest, warnings) -> normalize(work, options, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See pegasus log-norm --help.");
            return 2;
        }
    }

    private static void normalize(Path output, Map<String,String> options, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        double percent = Double.parseDouble(options.getOrDefault("percent-cells", "0.05"));
        double target = Double.parseDouble(options.getOrDefault("norm-count", "100000"));
        if (!Double.isFinite(percent) || percent < 0 || percent > 100)
            throw new IOException("--percent-cells must be between 0 and 100");
        if (!Double.isFinite(target) || target < 0)
            throw new IOException("--norm-count must be finite and nonnegative");
        var matrix = AnalysisFileSupport.input(options, "matrix");
        var features = AnalysisFileSupport.input(options, "features");
        var barcodes = AnalysisFileSupport.input(options, "barcodes");
        Path raw = output.resolve("canonical");
        var counts = SparseCounts.canonicalize(matrix.path(), features.path(), barcodes.path(), raw,
                SparseCounts.Kind.RAW_UMI, "Gene Expression", 250000, true);
        Path mtx = raw.resolve("matrix.mtx");
        int[] detected = new int[counts.features().size()];
        readEntries(mtx, (gene, cell, count) -> detected[gene]++);
        boolean[] robust = new boolean[detected.length];
        int[] index = new int[detected.length];
        int retained = 0;
        try (var qc = VariantScoreAnalysis.output(output, "gene-qc.tsv",
                     "feature_id", "n_cells", "percent_cells", "robust", "output_row");
             var kept = Files.newBufferedWriter(output.resolve("features.tsv"))) {
            for (int gene = 0; gene < detected.length; gene++) {
                var feature = counts.features().get(gene);
                double pct = (double)detected[gene] / counts.cells().size() * 100;
                if (detected[gene] > 0) {
                    index[gene] = ++retained;
                    robust[gene] = pct >= percent;
                    kept.write(feature.id() + "\t" + feature.name());
                    if (!feature.type().isEmpty()) kept.write("\t" + feature.type());
                    kept.newLine();
                }
                qc.printRecord(feature.id(), detected[gene], pct, robust[gene], index[gene]);
            }
        }
        double[] scales = new double[counts.cells().size()];
        readEntries(mtx, (gene, cell, count) -> { if (robust[gene]) scales[cell] += count; });
        try (var table = VariantScoreAnalysis.output(output, "cell-scales.tsv", "barcode", "robust_count_sum", "scale")) {
            for (int cell = 0; cell < scales.length; cell++) {
                double total = scales[cell];
                if (total == 0) throw new IOException("Zero robust-gene count total for barcode " + counts.cells().get(cell)
                        + ". Inspect the input depth and --percent-cells. Pegasus cannot divide by zero.");
                scales[cell] = target / total;
                table.printRecord(counts.cells().get(cell), total, scales[cell]);
            }
        }
        try (var result = Files.newBufferedWriter(output.resolve("matrix.mtx"))) {
            result.write("%%MatrixMarket matrix coordinate real general\n");
            result.write(retained + " " + scales.length + " " + counts.outputEntries() + "\n");
            readEntries(mtx, (gene, cell, count) -> {
                // Upstream multiplies float32 counts by a float64 scale and stores float32 before log1p.
                float scaled = (float)(count * scales[cell]);
                float logged = (float)Math.log1p(scaled);
                result.write(index[gene] + " " + (cell + 1) + " " + logged + "\n");
            });
        }
        Files.copy(raw.resolve("barcodes.tsv"), output.resolve("barcodes.tsv"));
        FollowupSupport.removeTree(raw);
        for (var pin : List.of(matrix, features, barcodes)) pin.check();
        manifest.put("source_sha256", Map.of("matrix", matrix.sha256(), "features", features.sha256(), "barcodes", barcodes.sha256()));
        manifest.put("norm_count", target);
        manifest.put("percent_cells", percent);
        manifest.put("cells", scales.length);
        manifest.put("retained_genes", retained);
        manifest.put("source_edition", "pegasuspy 1.7.0 sparse identify_robust_genes and log_norm");
        if (counts.zeroInputEntries() > 0) warnings.add("Explicit zero coordinates were retained. Pegasus counts stored positions when identifying robust genes.");
        if (counts.excludedFeatures() > 0) warnings.add("Excluded " + counts.excludedFeatures() + " features outside Gene Expression.");
    }

    @FunctionalInterface
    private interface EntryConsumer { void accept(int gene, int cell, float count) throws IOException; }

    /** Read only the canonical file written by SparseCounts, ordered by cell and then feature. */
    private static void readEntries(Path path, EntryConsumer consumer) throws IOException {
        try (BufferedReader reader = Files.newBufferedReader(path)) {
            String line;
            do { line = reader.readLine(); } while (line != null && line.startsWith("%"));
            if (line == null) throw new IOException("Missing canonical matrix dimensions");
            while ((line = reader.readLine()) != null) {
                int first = line.indexOf(' '), second = line.indexOf(' ', first + 1);
                int gene = Integer.parseInt(line, 0, first, 10) - 1;
                int cell = Integer.parseInt(line, first + 1, second, 10) - 1;
                consumer.accept(gene, cell, (float)Long.parseLong(line, second + 1, line.length(), 10));
            }
        }
    }
}
