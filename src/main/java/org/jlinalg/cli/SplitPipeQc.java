/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.ToDoubleFunction;
import java.util.regex.Pattern;

/**
 * P085, snRNA/clustering/clustering_scvi.ipynb, cells 11-14 at 5775f130506d80917461fb27226f44130e2ba783.
 * The five input columns describe observations after CellBender, Scrublet and Scanpy QC measurement.
 * Each row has a distinct observation index. The barcode used for cell 12 need not be distinct.
 */
final class SplitPipeQc {
    private SplitPipeQc() {}

    static final String HEADER = "cell_barcode\tBatch\ttotal_counts\tpct_counts_mt\tdoublet_scores";
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final List<String> STAGES = List.of(
            "lt_p95_total_counts", "lt_p95_pct_counts_mt", "lt_p95_doublet_scores", "strict_pass",
            "source_member", "source_ge250", "source_mt_le10", "source_le50000", "source_batch5_ge500", "source_batch5_mt_le5",
            "qualified_member", "qualified_ge250", "qualified_mt_le10", "qualified_le50000", "qualified_batch5_ge500", "qualified_batch5_mt_le5");

    private static final class Membership {
        int occurrences;
        boolean passed;
    }

    private record Row(String line, Batch batch, Membership global, Membership qualified,
                       double counts, double mt, double doublet) {}

    private static final class Batch {
        final String label;
        final List<Row> rows = new ArrayList<>();
        final Map<String, Membership> byBarcode = new HashMap<>();
        final long[] kept = new long[STAGES.size()];
        double counts95, mt95, doublet95;

        Batch(String label) {
            this.label = label;
        }

        void selectBarcodes() {
            counts95 = quantile(rows, Row::counts);
            mt95 = quantile(rows, Row::mt);
            doublet95 = quantile(rows, Row::doublet);
            for (Row r : rows) {
                if (r.counts < counts95 && r.mt < mt95 && r.doublet < doublet95) {
                    r.global.passed = true;
                    r.qualified.passed = true;
                }
            }
        }
    }

    /** pandas Series.quantile(0.95), linear interpolation at a zero-based fractional index. */
    private static double quantile(List<Row> rows, ToDoubleFunction<Row> value) {
        double[] sorted = rows.stream().mapToDouble(value).toArray();
        Arrays.sort(sorted);
        double index = (sorted.length - 1) * 0.95;
        double lo = sorted[(int) index], hi = sorted[(int) Math.ceil(index)];
        double fraction = index - (int) index;
        return fraction < 0.5 ? lo + (hi - lo) * fraction : hi - (hi - lo) * (1 - fraction);
    }

    private static double number(String text, String column, int line, double max) throws IOException {
        double value = DECIMAL.matcher(text).matches() ? Double.parseDouble(text) : Double.NaN;
        if (!Double.isFinite(value) || value < 0 || value > max) {
            throw new IOException("Invalid " + column + " on line " + line + ". Supply a finite nonnegative decimal"
                    + (max == Double.MAX_VALUE ? "" : " at most " + max) + ".");
        }
        return value;
    }

    static Map<String, Long> run(Path input, Path dir, List<String> warnings) throws IOException {
        Map<String, Batch> batches = new LinkedHashMap<>();
        Map<String, Membership> barcodes = new HashMap<>();
        List<Row> rows = new ArrayList<>();
        long repeatedPairs = 0;
        try (var in = FollowupSupport.textReader(input)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Expected exact TSV header " + HEADER);
            String line;
            while ((line = in.readLine()) != null) {
                int n = rows.size() + 2;
                String[] fields = line.split("\t", -1);
                if (fields.length != 5 || fields[0].isBlank() || fields[1].isBlank()
                        || line.chars().anyMatch(c -> c != '\t' && Character.isISOControl(c))) {
                    throw new IOException("Expected five fields and nonblank cell_barcode and Batch labels on line " + n);
                }
                Batch batch = batches.computeIfAbsent(fields[1], Batch::new);
                Membership global = barcodes.computeIfAbsent(fields[0], key -> new Membership());
                Membership local = batch.byBarcode.computeIfAbsent(fields[0], key -> new Membership());
                global.occurrences++;
                if (++local.occurrences == 2) repeatedPairs++;
                Row row = new Row(line, batch, global, local,
                        number(fields[2], "total_counts", n, Double.MAX_VALUE),
                        number(fields[3], "pct_counts_mt", n, 100),
                        number(fields[4], "doublet_scores", n, 1));
                batch.rows.add(row);
                rows.add(row);
            }
        }
        if (rows.isEmpty()) throw new IOException("Provide at least one QC observation after the header.");
        for (Batch batch : batches.values()) batch.selectBarcodes();

        long repeated = barcodes.values().stream().filter(m -> m.occurrences > 1).count();
        long crossBatch = rows.stream().filter(r -> r.global.occurrences > r.qualified.occurrences)
                .map(Row::global).distinct().count();
        Map<String, Long> metrics = new LinkedHashMap<>();
        metrics.put("input_rows", (long) rows.size());
        metrics.put("batches", (long) batches.size());
        metrics.put("repeated_barcodes", repeated);
        metrics.put("cross_batch_barcodes", crossBatch);
        metrics.put("repeated_batch_barcodes", repeatedPairs);
        long differences = writeRows(dir, rows);
        metrics.put("difference_rows", differences);
        writeBatches(dir, batches, metrics);
        metrics.put("output_rows", metrics.get("source_batch5_mt_le5"));
        metrics.put("qualified_output_rows", metrics.get("qualified_batch5_mt_le5"));
        if (repeated > 0) {
            warnings.add(repeated + " repeated barcodes, including " + crossBatch + " shared across batches. "
                    + repeatedPairs + " batch/barcode pairs repeat within a batch. The notebook tests barcode membership globally. "
                    + differences + " rows differ between strict, global or batch-qualified selection. "
                    + "Review qc-differences.tsv and qc-decisions.tsv before using qc-kept.tsv. No rows were deduplicated.");
        }
        if (metrics.get("output_rows") == 0) {
            warnings.add("No observations passed P085 QC. Check the input scale, batch sizes and ties in qc-batches.tsv. "
                    + "The three percentile comparisons are strict.");
        }
        return metrics;
    }

    private static long writeRows(Path dir, List<Row> rows) throws IOException {
        long differences = 0;
        String header = "input_row\t" + HEADER + "\tbarcode_occurrences\tbatch_barcode_occurrences\t"
                + String.join("\t", STAGES) + "\n";
        try (var out = Files.newBufferedWriter(dir.resolve("qc-decisions.tsv"));
             var diff = Files.newBufferedWriter(dir.resolve("qc-differences.tsv"));
             var kept = Files.newBufferedWriter(dir.resolve("qc-kept.tsv"))) {
            out.write(header);
            diff.write(header);
            kept.write(HEADER + "\n");
            int index = 0;
            for (Row r : rows) {
                Batch batch = r.batch;
                boolean counts = r.counts < batch.counts95, mt = r.mt < batch.mt95, doublet = r.doublet < batch.doublet95;
                boolean strict = counts && mt && doublet;
                boolean ge250 = r.counts >= 250;
                boolean mt10 = ge250 && r.mt <= 10;
                boolean le50000 = mt10 && r.counts <= 50000;
                boolean batch5 = batch.label.equals("Batch5");
                boolean ge500 = le50000 && (!batch5 || r.counts >= 500);
                boolean mt5 = ge500 && (!batch5 || r.mt <= 5);
                boolean s = r.global.passed, q = r.qualified.passed;
                boolean[] flags = {counts, mt, doublet, strict,
                        s, s && ge250, s && mt10, s && le50000, s && ge500, s && mt5,
                        q, q && ge250, q && mt10, q && le50000, q && ge500, q && mt5};
                StringBuilder line = new StringBuilder().append(++index).append('\t').append(r.line)
                        .append('\t').append(r.global.occurrences).append('\t').append(r.qualified.occurrences);
                for (int i = 0; i < flags.length; i++) {
                    if (flags[i]) batch.kept[i]++;
                    line.append('\t').append(flags[i]);
                }
                String decision = line.append('\n').toString();
                out.write(decision);
                if (strict != q || q != s) {
                    differences++;
                    diff.write(decision);
                }
                if (s && mt5) kept.write(r.line + "\n");
            }
        }
        return differences;
    }

    private static void writeBatches(Path dir, Map<String, Batch> batches, Map<String, Long> metrics) throws IOException {
        try (var out = Files.newBufferedWriter(dir.resolve("qc-batches.tsv"))) {
            out.write("Batch\tinput_rows\tp95_total_counts\tp95_pct_counts_mt\tp95_doublet_scores\t"
                    + String.join("\t", STAGES) + "\n");
            for (Batch batch : batches.values()) {
                out.write(batch.label + "\t" + batch.rows.size() + "\t" + batch.counts95 + "\t" + batch.mt95
                        + "\t" + batch.doublet95);
                for (int i = 0; i < STAGES.size(); i++) {
                    out.write("\t" + batch.kept[i]);
                    metrics.merge(STAGES.get(i), batch.kept[i], Long::sum);
                }
                out.write("\n");
            }
        }
    }
}
