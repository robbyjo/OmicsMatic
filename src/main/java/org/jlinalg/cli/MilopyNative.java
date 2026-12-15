/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

final class MilopyNative {
    private MilopyNative() {}
    static final Set<String> COUNTS = Set.of("edition", "membership", "cells", "neighborhoods", "metadata",
            "cell-col", "sample-col", "sample-levels");
    static final Set<String> FDR = Set.of("edition", "table", "id-col", "p-col", "distance-col");

    static String edition(Map<String, String> opt, Map<String, Object> manifest) throws IOException {
        String version = FollowupSupport.required(opt, "edition");
        if (!(version.equals("0.0.999") || version.equals("0.1.1")))
            throw new IOException("Choose milopy --edition 0.0.999 or 0.1.1");
        manifest.put("edition", version);
        return version;
    }

    private record GroupTable(List<String> centers, Path names, MilopyCounts.Result counts) {}
    private static GroupTable groupCounts(Map<String, String> opt, Map<String, Object> manifest, List<String> warnings,
                                          String kind, String column) throws IOException {
        var cells = MilopyTable.axis(GgdistData.file(opt, "cells", manifest), "cell");
        Path neighborhoods = GgdistData.file(opt, "neighborhoods", manifest);
        var centers = MilopyTable.axis(neighborhoods, "index_cell");
        var graphIds = new HashSet<>(cells);
        for (String center : centers) if (!graphIds.contains(center))
            throw new IOException("Neighbourhood index_cell is missing from the cell axis: " + center);
        var membership = MilopyMatrix.read(GgdistData.file(opt, "membership", manifest), cells.size(), centers.size());
        int[] values = new int[membership.values().length];
        for (int i = 0; i < values.length; i++) {
            double v = membership.values()[i];
            if (v < 0 || v != Math.rint(v) || v > Integer.MAX_VALUE)
                throw new IOException("Supply nonnegative integer cell-by-neighbourhood membership values");
            values[i] = (int) v;
        }
        String cellColumn = opt.getOrDefault("cell-col", "cell");
        var labels = new HashMap<String, String>();
        try (var table = MilopyTable.open(GgdistData.file(opt, "metadata", manifest))) {
            int id = table.column(cellColumn), label = table.column(column);
            for (CSVRecord row; (row = table.next()) != null;) {
                String cell = row.get(id);
                if (cell.isEmpty() || labels.putIfAbsent(cell, row.get(label)) != null)
                    throw new IOException("Empty or duplicate cell in metadata: " + cell);
            }
        }
        int missing = 0;
        var categories = new ArrayList<String>(cells.size());
        for (String cell : cells) {
            String value = labels.get(cell);
            if (value == null) throw new IOException("Missing metadata for cell " + cell);
            if (value.isEmpty()) missing++;
            categories.add(value.isEmpty() ? null : value);
        }
        if (missing > 0) warnings.add(missing + " cells had an empty " + kind + " field and contributed to no " + kind + " count. Check the metadata.");
        var levels = opt.containsKey(kind + "-levels") ? MilopyTable.axis(GgdistData.file(opt, kind + "-levels", manifest), kind) : null;
        var result = MilopyCounts.count(centers.size(), membership.offsets(), membership.indices(), values, categories, levels);
        manifest.put("cells", cells.size());
        manifest.put("neighborhoods", centers.size());
        manifest.put(kind + "s", result.samples().size());
        manifest.put("missing_" + kind + "_cells", missing);
        manifest.put(kind + "_column", column);
        return new GroupTable(centers, neighborhoods, result);
    }

    static void counts(Map<String, String> opt, Path dir, Map<String, Object> manifest, List<String> warnings) throws IOException {
        edition(opt, manifest);
        var group = groupCounts(opt, manifest, warnings, "sample", opt.getOrDefault("sample-col", "sample"));
        var centers = group.centers();
        var result = group.counts();
        try (var matrix = Files.newBufferedWriter(dir.resolve("counts.mtx"))) {
            matrix.write("%%MatrixMarket matrix coordinate integer general\n");
            matrix.write(centers.size() + " " + result.samples().size() + " " + result.counts().length + "\n");
            for (int n = 0; n < centers.size(); n++)
                for (int j = result.rowOffsets()[n]; j < result.rowOffsets()[n + 1]; j++)
                    matrix.write((n + 1) + " " + (result.sampleIndices()[j] + 1) + " " + result.counts()[j] + "\n");
        }
        try (var output = VariantScoreAnalysis.output(dir, "samples.tsv", "sample")) {
            for (String sample : result.samples()) output.printRecord(sample);
        }
        try (var table = MilopyTable.open(group.names());
             var output = VariantScoreAnalysis.output(dir, "neighborhoods.tsv", table.header.toArray(String[]::new))) {
            for (CSVRecord row; (row = table.next()) != null;) output.printRecord(row.toList().toArray());
        }
    }

    static final Set<String> ANNOTATE = Set.of("edition", "membership", "cells", "neighborhoods", "metadata",
            "cell-col", "annotation-col", "annotation-levels", "min-fraction", "scipy-version", "membership-dtype");

    static void annotate(Map<String, String> opt, Path dir, Map<String, Object> manifest, List<String> warnings) throws IOException {
        String version = edition(opt, manifest);
        String scipyVersion = opt.getOrDefault("scipy-version", version.equals("0.0.999") ? "1.8.1" : "1.11.4");
        manifest.put("scipy_version", scipyVersion);
        String labelColumn = FollowupSupport.required(opt, "annotation-col");
        var group = groupCounts(opt, manifest, warnings, "annotation", labelColumn);
        String dtype = opt.getOrDefault("membership-dtype", "integer");
        manifest.put("membership_dtype", dtype);
        var result = MilopyAnnotation.fromCounts(version, scipyVersion, dtype, group.counts());
        Double cutoff = opt.containsKey("min-fraction") ? FollowupSupport.number(opt, "min-fraction", 0) : null;
        if (cutoff != null && !(cutoff >= 0 && cutoff <= 1)) throw new IOException("Use --min-fraction between 0 and 1");
        double comparisonCutoff = cutoff == null ? Double.NEGATIVE_INFINITY : cutoff;
        if (dtype.equals("float32")) comparisonCutoff = (float) comparisonCutoff;
        String idHeading = "index_cell";
        while (result.labels().contains(idHeading)) idHeading += "_";
        var header = new ArrayList<String>();
        header.add(idHeading);
        header.addAll(result.labels());
        int unlabeled = 0;
        try (var output = VariantScoreAnalysis.output(dir, "annotations.tsv", "index_cell", "nhood_annotation", "nhood_annotation_frac", "display_label");
             var fractions = VariantScoreAnalysis.output(dir, "fractions.tsv", header.toArray(String[]::new))) {
            for (int i = 0; i < group.centers().size(); i++) {
                String cell = group.centers().get(i);
                int winner = result.winnerIndices()[i];
                String label = winner < 0 ? "" : result.labels().get(winner);
                double fraction = result.winnerFractions()[i];
                String display = fraction < comparisonCutoff ? "Mixed" : label;
                output.printRecord(cell, label, fraction, display);
                Object[] row = new Object[header.size()];
                row[0] = cell;
                for (int j = 0; j < result.labels().size(); j++) row[j + 1] = result.fraction(i, j);
                fractions.printRecord(row);
                if (result.labeledMemberships()[i] == 0) unlabeled++;
            }
        }
        if (unlabeled > 0) warnings.add(unlabeled + " neighbourhoods have no labeled votes. Inspect the membership and annotations before interpreting a majority label.");
        manifest.put("fractions_id_column", idHeading);
        manifest.put("neighborhoods_without_labeled_votes", unlabeled);
        if (cutoff != null) manifest.put("mixed_below_fraction", cutoff);
    }

    static void fdr(Map<String, String> opt, Path dir, Map<String, Object> manifest, List<String> warnings) throws IOException {
        String version = edition(opt, manifest);
        var ids = new ArrayList<String>();
        var p = new ArrayList<Double>();
        var distance = new ArrayList<Double>();
        try (var table = MilopyTable.open(GgdistData.file(opt, "table", manifest))) {
            int id = table.column(opt.getOrDefault("id-col", "index_cell"));
            int pv = table.column(opt.getOrDefault("p-col", "PValue"));
            int d = table.column(opt.getOrDefault("distance-col", "kth_distance"));
            var seen = new HashSet<String>();
            for (CSVRecord row; (row = table.next()) != null;) {
                ids.add(MilopyTable.unique(seen, row.get(id), "neighbourhood ID"));
                p.add(number(row.get(pv)));
                distance.add(number(row.get(d)));
            }
        }
        double[] pValues = p.stream().mapToDouble(Double::doubleValue).toArray();
        double[] kthDistances = distance.stream().mapToDouble(Double::doubleValue).toArray();
        double[] adjusted = MilopyCounts.spatialFdr(version, pValues, kthDistances);
        if (MilopyCounts.hasBackendSensitiveTies(pValues, kthDistances))
            warnings.add("Tied zero P-values have mixed zero and positive weights. Native results use scalar NumPy sort order. An accelerated NumPy build can assign undefined leading ratios to different rows. Use the study's original runtime to compare these rows.");
        int missing = 0;
        try (var output = VariantScoreAnalysis.output(dir, "spatial-fdr.tsv", "index_cell", "PValue", "kth_distance", "SpatialFDR")) {
            for (int i = 0; i < ids.size(); i++) {
                if (!Double.isFinite(adjusted[i])) missing++;
                output.printRecord(ids.get(i), p.get(i), distance.get(i), adjusted[i]);
            }
        }
        if (missing > 0) warnings.add(missing + " neighbourhoods have an undefined spatial FDR in this revision. Inspect their P-values and kth-neighbour distances before interpretation.");
        manifest.put("neighborhoods", ids.size());
        manifest.put("nonfinite_spatial_fdr", missing);
    }

    private static double number(String input) {
        return switch (input.trim()) {
            case "", "NA", "NaN", "nan" -> Double.NaN;
            case "inf", "+inf", "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-inf", "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(input);
        };
    }
}
