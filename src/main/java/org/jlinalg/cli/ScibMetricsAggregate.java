/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVPrinter;

/** Aggregate unscaled metric columns using scib-metrics 0.3.3 Benchmarker.get_results. */
final class ScibMetricsAggregate {
    static final String BATCH = "Batch correction", BIO = "Bio conservation", AGG = "Aggregate score", TYPE = "Metric Type";
    static final CSVFormat TSV = CSVFormat.RFC4180.builder().setDelimiter('\t').setRecordSeparator("\n").get();
    private static final Map<String,String> CLEAN = Map.ofEntries(
            Map.entry("silhouette_label", "Silhouette label"), Map.entry("silhouette_batch", "Silhouette batch"),
            Map.entry("isolated_labels", "Isolated labels"), Map.entry("nmi_ari_cluster_labels_leiden_nmi", "Leiden NMI"),
            Map.entry("nmi_ari_cluster_labels_leiden_ari", "Leiden ARI"), Map.entry("nmi_ari_cluster_labels_kmeans_nmi", "KMeans NMI"),
            Map.entry("nmi_ari_cluster_labels_kmeans_ari", "KMeans ARI"), Map.entry("clisi_knn", "cLISI"),
            Map.entry("ilisi_knn", "iLISI"), Map.entry("kbet_per_label", "KBET"),
            Map.entry("graph_connectivity", "Graph connectivity"), Map.entry("pcr_comparison", "PCR comparison"));
    private ScibMetricsAggregate() {}

    static void run(Path input, Path output, boolean scale, boolean clean, List<String> warnings) throws IOException {
        String name = input.getFileName().toString().toLowerCase(Locale.ROOT);
        CSVFormat csv = TSV.builder().setDelimiter(name.matches(".*\\.csv(\\.gz)?") ? ',' : '\t').setIgnoreEmptyLines(true).get();
        try (var reader = FollowupSupport.textReader(input)) {
            reader.mark(1);
            if (reader.read() != 0xfeff) reader.reset();
            try (var parser = csv.parse(reader)) {
                var records = parser.getRecords();
                if (records.size() < 3) throw new IOException("Supply raw metric scores for at least one embedding and a final Metric Type row");
                var header = records.get(0);
                var types = records.get(records.size()-1);
                for (var record : records) GgdistData.size(record, header.size());
                if (!Set.of("", "Embedding").contains(header.get(0)) || !TYPE.equals(types.get(0)))
                    throw new IOException("Expected an Embedding index and a final Metric Type row in the original unscaled result table");
                List<Integer> indices = new ArrayList<>();
                var columns = new ArrayList<String>(List.of("Embedding"));
                var classes = new ArrayList<String>();
                for (int j = 1; j < header.size(); j++) {
                    String type = types.get(j), key = header.get(j);
                    if (AGG.equals(type)) continue;
                    if (!BIO.equals(type) && !BATCH.equals(type)) throw new IOException("Unrecognized metric type '" + type + "' for " + key);
                    String label = clean ? CLEAN.getOrDefault(key, key) : key;
                    if (label.isBlank() || columns.contains(label) || Set.of(BATCH,BIO,"Total").contains(label))
                        throw new IOException("Duplicate, reserved or empty metric name '" + label + "'");
                    indices.add(j);
                    columns.add(label);
                    classes.add(type);
                }
                if (!classes.containsAll(List.of(BATCH,BIO))) throw new IOException("0.3.3 requires both Batch correction and Bio conservation columns for Total. Supply scores from both classes");
                int n = records.size()-2, p = indices.size();
                var embeddings = new HashSet<String>();
                double[][] values = new double[n][p];
                for (int i = 0; i < n; i++) {
                    var row = records.get(i+1);
                    MilopyTable.unique(embeddings, row.get(0), "embedding");
                    if (TYPE.equals(row.get(0))) throw new IOException("Expected exactly one Metric Type footer");
                    for (int j = 0; j < p; j++) {
                        double v = GgdistData.number(row.get(indices.get(j)));
                        if (Double.isInfinite(v)) throw new IOException("Infinite score for " + row.get(0) + " in " + columns.get(j+1) + ". Supply finite scores or NaN");
                        values[i][j] = v;
                    }
                }
                if (scale) for (int j = 0; j < p; j++) minMax(values, j);
                columns.addAll(List.of(BATCH,BIO,"Total"));
                try (var printer = new CSVPrinter(Files.newBufferedWriter(output), TSV)) {
                    printer.printRecord(columns);
                    for (int i = 0; i < n; i++) {
                        var row = new ArrayList<Object>();
                        row.add(records.get(i+1).get(0));
                        double batch = 0, bio = 0;
                        int nb = 0, nc = 0;
                        for (int j = 0; j < p; j++) {
                            double v = values[i][j];
                            row.add(v);
                            if (Double.isNaN(v)) continue;
                            if (BATCH.equals(classes.get(j))) { batch += v; nb++; }
                            else { bio += v; nc++; }
                        }
                        batch /= nb;
                        bio /= nc;
                        if (nb == 0 || nc == 0) warnings.add("Embedding '" + row.get(0) + "' has a class with no observed metrics. Its Total is NaN. Inspect missing source scores.");
                        row.addAll(List.of(batch, bio, 0.4 * batch + 0.6 * bio));
                        printer.printRecord(row);
                    }
                    var footer = new ArrayList<>(List.of(TYPE));
                    footer.addAll(classes);
                    footer.addAll(List.of(AGG,AGG,AGG));
                    printer.printRecord(footer);
                }
            }
        }
    }

    private static void minMax(double[][] values, int j) {
        double lo = Double.POSITIVE_INFINITY, hi = Double.NEGATIVE_INFINITY;
        for (double[] row : values) if (!Double.isNaN(row[j])) {
            lo = Math.min(lo,row[j]);
            hi = Math.max(hi,row[j]);
        }
        if (lo == Double.POSITIVE_INFINITY) return;
        double range = hi - lo;
        double factor = 1 / (range < 10 * Math.ulp(1.0) ? 1 : range);
        double offset = -lo * factor;
        for (double[] row : values) row[j] = row[j] * factor + offset;
    }
}
