/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.plot.PheatmapPreparation;
import static org.jlinalg.cli.AnalysisFileSupport.field;
import static org.jlinalg.cli.AnalysisFileSupport.number;
import static org.jlinalg.cli.SeuratGrouping.label;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Display transformations on AverageExpression data, with separate heart and atlas conventions. */
record SeuratHeatmap(String profile, Pin features, Map<String,String> owners) {
    private record Marker(String gene, String cluster, long row) {}

    static SeuratHeatmap select(Path dir, SeuratGrouping groups, Pin markers, String profile,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (groups.names().size() < 2) throw new IOException("Provide at least two observed groups for scaling");
        if (groups.names().contains("gene")) throw new IOException("Rename the group called gene before plotting");
        int cap = switch (profile) {
            case "positional" -> 10;
            case "granular" -> 30;
            case "heart" -> 0;
            default -> throw new IOException("Choose --profile heart, positional or granular");
        };
        manifest.put("profile", profile);
        manifest.put("group_labels", "original annotations");
        if (cap == 0) {
            manifest.put("scaling", "uncentered, divisor sqrt(sum(x^2)/(n-1))");
            return new SeuratHeatmap(profile, markers, Map.of());
        }
        manifest.put("scaling", "gene-wise sample z score, constant rows zero");
        if (profile.equals("positional"))
            warnings.add("WARNING. Positional scaling is inferred from the granular notebook. Verify the original mat_z.");
        var selected = new HashMap<String,List<Marker>>();
        var seen = new HashMap<String,Set<String>>();
        int missing = 0, passed = 0;
        try (var csv = SeuratGrouping.open(markers.path(), "gene", "cluster", "p_val_adj", "avg_log2FC")) {
            for (var row : csv) {
                var gene = label(field(row, "gene"));
                var cluster = label(field(row, "cluster"));
                if (!seen.computeIfAbsent(cluster, k -> new HashSet<>()).add(gene))
                    throw new IOException("Duplicate marker " + gene + " in cluster " + cluster);
                String p = field(row, "p_val_adj"), fc = field(row, "avg_log2FC");
                if (p.equals("NA") || fc.equals("NA")) {
                    missing++;
                    continue;
                }
                double adj = number(p, "p_val_adj");
                double change = number(fc, "avg_log2FC");
                if (adj < 0 || adj > 1) throw new IOException("Expected p_val_adj between 0 and 1 at row " + row.getRecordNumber());
                if (adj >= 0.05 || change <= 1) continue;
                passed++;
                var block = selected.computeIfAbsent(cluster, k -> new ArrayList<>());
                if (block.size() < cap) block.add(new Marker(gene, cluster, row.getRecordNumber()));
            }
        }
        if (missing > 0) warnings.add("Excluded " + missing + " markers with NA statistics. Check the source table.");
        if (selected.isEmpty()) throw new IOException("No markers pass p_val_adj < 0.05 and avg_log2FC > 1");
        var unknown = new TreeSet<>(selected.keySet());
        unknown.removeAll(groups.names());
        if (!unknown.isEmpty()) throw new IOException("No cells for selected cluster " + unknown.first()
                + ". Check original cluster labels and subset membership");
        var owners = new LinkedHashMap<String,String>();
        int kept = 0;
        try (var table = output(dir, "memberships.tsv", "gene", "cluster", "rank", "source_row", "chosen");
             var unique = output(dir, "features.tsv", "gene")) {
            for (String group : groups.names()) {
                int rank = 0;
                for (Marker marker : selected.getOrDefault(group, List.of())) {
                    kept++;
                    boolean first = owners.putIfAbsent(marker.gene, group) == null;
                    table.printRecord(marker.gene, marker.cluster, ++rank, marker.row, first ? 1 : 0);
                    if (first) unique.printRecord(marker.gene);
                }
            }
        }
        if (owners.size() < 2) throw new IOException("Column correlations require at least two distinct selected markers");
        if (kept > owners.size()) warnings.add("Retained " + (kept - owners.size())
                + " additional memberships. First selected cluster determines row placement. Check memberships.tsv.");
        manifest.put("passing_marker_rows", passed);
        manifest.put("marker_limit_per_cluster", cap);
        manifest.put("memberships", kept);
        manifest.put("excluded_missing_statistics", missing);
        return new SeuratHeatmap(profile, Pin.read(dir.resolve("features.tsv")), owners);
    }

    private static int[] identity(int n) {
        return java.util.stream.IntStream.range(0, n).toArray();
    }

    private static int[] cluster(double[][] scores) {
        return PheatmapPreparation.prepare(scores, "none", false, true, "euclidean", "correlation",
                "ward.D2", new String[]{"#FFFFFF"}, new double[]{-1, 1}, "#DDDDDD").columnOrder();
    }

    private static double[][] reorder(double[][] a, int[] rows, int[] cols) {
        double[][] b = new double[rows.length][cols.length];
        for (int i = 0; i < rows.length; i++)
            for (int j = 0; j < cols.length; j++) b[i][j] = a[rows[i]][cols[j]];
        return b;
    }

    // Rescale first so squaring a large finite mean cannot overflow.
    private static double[][] scale(List<double[]> input, boolean heart, List<String> warnings) throws IOException {
        double[][] scores = new double[input.size()][];
        int zero = 0;
        for (int i = 0; i < scores.length; i++) {
            double[] v = input.get(i);
            double max = 0;
            for (double x : v) max = Math.max(max, Math.abs(x));
            double[] z = scores[i] = new double[v.length];
            if (max > 0) for (int j = 0; j < v.length; j++) z[j] = v[j] / max;
            double center = heart ? 0 : Arrays.stream(z).average().orElseThrow();
            double sum = 0;
            for (int j = 0; j < z.length; j++) {
                z[j] -= center;
                sum += z[j] * z[j];
            }
            if (sum == 0) {
                zero++;
                if (heart) Arrays.fill(z, Double.NaN);
            } else {
                double divisor = Math.sqrt(sum / (z.length - 1));
                for (int j = 0; j < z.length; j++) z[j] /= divisor;
            }
        }
        if (heart && zero == scores.length) throw new IOException("No finite heart scores. Verify marker expression");
        if (zero > 0) warnings.add(heart ? "WARNING. " + zero + " zero-norm markers have NaN scores. Inspect gray rows."
                : "Set " + zero + " constant markers to zero as in the granular notebook.");
        return scores;
    }

    void write(Path dir, List<String> names, SeuratGroupMatrix data, Map<String,Object> manifest,
               List<String> warnings) throws IOException {
        features.check();
        int n = data.genes.size(), m = names.size();
        boolean heart = profile.equals("heart"), positional = profile.equals("positional");
        var scores = scale(data.values, heart, warnings);
        int[] first = heart ? identity(m) : cluster(scores);
        int[] rows = identity(n);
        String[] labels = new String[n];
        boolean[] gaps = new boolean[n];
        Arrays.fill(labels, "");
        if (heart) {
            for (int i = 0; i < n; i++) labels[i] = data.genes.get(i);
        } else {
            Map<String,List<Integer>> blocks = new HashMap<>();
            for (int i = 0; i < n; i++)
                blocks.computeIfAbsent(owners.get(data.genes.get(i)), k -> new ArrayList<>()).add(i);
            int start = 0;
            for (int col : first) {
                String group = names.get(col);
                List<Integer> block = blocks.get(group);
                if (block == null) continue;
                block.sort(Comparator.<Integer>comparingDouble(i -> scores[i][col]).reversed());
                labels[start + (positional ? 0 : (block.size() - 1) / 2)] = group;
                for (int i : block) rows[start++] = i;
                if (start < n) gaps[start - 1] = true;
            }
        }
        // The positional plot reclusters the already reordered matrix. Granular stops after one pass.
        int[] cols = first.clone();
        if (positional) {
            int[] second = cluster(reorder(scores, rows, first));
            for (int i = 0; i < m; i++) cols[i] = first[second[i]];
        }
        double[][] values = reorder(scores, rows, cols);
        List<String> genes = Arrays.stream(rows).mapToObj(data.genes::get).toList();
        List<String> groups = Arrays.stream(cols).mapToObj(names::get).toList();
        manifest.put("column_clustering_passes", heart ? 0 : positional ? 2 : 1);
        try (var order = output(dir, "columns.tsv", "position", "input", "first_pass", "display")) {
            for (int i = 0; i < m; i++) order.printRecord(i + 1, names.get(i), names.get(first[i]), groups.get(i));
        }
        var header = new ArrayList<>(List.of("gene"));
        header.addAll(groups);
        int mismatches = 0;
        try (var info = output(dir, "rows.tsv", "gene", "assigned", "label", "gap_after", "input_index", "notebook_annotation");
             var table = output(dir, "heatmap.tsv", header.toArray(String[]::new))) {
            for (int i = 0; i < n; i++) {
                String gene = genes.get(i), assigned = owners.getOrDefault(gene, "");
                String notebook = positional ? owners.get(data.genes.get(i)) : "";
                if (positional && !assigned.equals(notebook)) mismatches++;
                info.printRecord(gene, assigned, labels[i], gaps[i] ? 1 : 0, rows[i] + 1, notebook);
                Object[] record = new Object[m + 1];
                record[0] = gene;
                for (int j = 0; j < m; j++) record[j + 1] = values[i][j];
                table.printRecord(record);
            }
        }
        if (positional) {
            manifest.put("annotation_disagreements", mismatches);
            warnings.add("WARNING. Positional notebook assigns annotations before reordering. " + mismatches
                    + " differ from displayed assignments. Inspect rows.tsv. The plot uses the ordered labels.");
        }
        SeuratHeatmapSvg.write(dir, profile, genes, groups, values, labels, gaps);
    }
}
