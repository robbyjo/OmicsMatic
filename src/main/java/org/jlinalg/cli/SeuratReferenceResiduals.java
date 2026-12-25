/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratTransfer.Matrix;

import static org.jlinalg.cli.AnalysisFileSupport.field;
import static org.jlinalg.cli.AnalysisFileSupport.number;
import static org.jlinalg.cli.AnalysisFileSupport.open;

/** Seurat 5.6.0 FetchResiduals_reference for a fitted single log_umi predictor. */
final class SeuratReferenceResiduals {
    private SeuratReferenceResiduals() {}

    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    private static final List<String> MODEL = List.of("feature", "theta", "intercept", "log_umi",
            "residual_mean", "min_variance", "clip_min", "clip_max");
    private static final long MAX_EXACT_COUNT = (1L << 53) - 1;

    private record Gene(double theta, double intercept, double slope, double mean) {}
    private record Model(Map<String,Gene> genes, String minimum, double lower, double upper) {}

    static Matrix transform(Matrix counts, List<String> features, Pin model, Pin depths) throws IOException {
        if (features.isEmpty() || new HashSet<>(features).size() != features.size())
            throw new IOException("Supply distinct SCT features in projection order");
        int n = counts.ids().size();
        if (n == 0) throw new IOException("Supply query cells for SCT residuals");
        var columns = new HashMap<String,Integer>();
        for (int j = 1; j < counts.header().size(); j++) {
            String gene = counts.header().get(j);
            if (columns.put(gene, j - 1) != null) throw new IOException("Duplicate count feature " + gene);
        }
        Model fit = readModel(model);
        for (String gene : features) {
            if (!columns.containsKey(gene)) throw new IOException("Missing query counts for " + gene);
            if (!fit.genes().containsKey(gene)) throw new IOException("Missing reference SCT model for " + gene);
        }
        double[] logDepth = readDepths(counts, depths);
        if ((long) n * features.size() > Runtime.getRuntime().maxMemory() / Double.BYTES)
            throw new IOException("SCT query residuals exceed the Java heap. Increase -Xmx or reduce the panel");
        double[][] result = new double[n][features.size()];
        double[] mu = new double[n];
        double bound = Math.sqrt(n);
        for (int j = 0; j < features.size(); j++) {
            String gene = features.get(j);
            Gene g = fit.genes().get(gene);
            int column = columns.get(gene);
            for (int i = 0; i < n; i++) {
                mu[i] = Math.exp(g.intercept() + g.slope() * logDepth[i]);
                if (!Double.isFinite(mu[i]))
                    throw new IOException("Nonfinite SCT fitted mean for " + gene + " in " + counts.ids().get(i));
            }
            double floor = minimum(fit.minimum(), mu);
            for (int i = 0; i < n; i++) {
                double variance = Math.max(floor, mu[i] + mu[i] * mu[i] / g.theta());
                if (!(variance > 0) || !Double.isFinite(variance))
                    throw new IOException("Invalid SCT variance for " + gene + " in " + counts.ids().get(i));
                double residual = (counts.data()[i][column] - mu[i]) / Math.sqrt(variance);
                // get_residuals clips first. Seurat subtracts the reference mean before its own clip.
                double centered = Math.max(-bound, Math.min(bound, residual)) - g.mean();
                result[i][j] = Math.max(fit.lower(), Math.min(fit.upper(), centered));
            }
        }
        var header = new ArrayList<String>();
        header.add("cell");
        header.addAll(features);
        return new Matrix(counts.ids(), List.copyOf(header), result);
    }

    private static double minimum(String setting, double[] mu) throws IOException {
        return switch (setting) {
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            // FetchResiduals_reference fixes the nonzero UMI median at one.
            case "umi_median" -> (1.0 / 5) * (1.0 / 5);
            case "model_mean" -> Arrays.stream(mu).average().orElseThrow();
            case "model_median" -> {
                double[] sorted = mu.clone();
                Arrays.sort(sorted);
                int mid = sorted.length / 2;
                yield sorted.length % 2 == 1 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2;
            }
            default -> {
                double value = number(setting, "min_variance");
                if (value < 0) throw new IOException("Use nonnegative min_variance or -Inf");
                yield value;
            }
        };
    }

    private static Model readModel(Pin pin) throws IOException {
        var genes = new HashMap<String,Gene>();
        String minimum = null;
        double lower = 0, upper = 0;
        try (var table = open(pin.path(), TSV, MODEL.toArray(String[]::new))) {
            if (!table.getHeaderNames().equals(MODEL)) throw new IOException("Expected model columns " + MODEL);
            for (var row : table) {
                String gene = id(row, "feature");
                String t = field(row, "theta");
                double theta = t.equals("Inf") ? Double.POSITIVE_INFINITY : number(t, "theta");
                if (!(theta > 0)) throw new IOException("Expected positive theta or Inf for " + gene);
                var g = new Gene(theta, number(field(row, "intercept"), "intercept"),
                        number(field(row, "log_umi"), "log_umi"),
                        number(field(row, "residual_mean"), "residual_mean"));
                if (genes.put(gene, g) != null) throw new IOException("Duplicate SCT model feature " + gene);
                String setting = field(row, "min_variance");
                double lo = number(field(row, "clip_min"), "clip_min");
                double hi = number(field(row, "clip_max"), "clip_max");
                if (lo >= hi) throw new IOException("Require clip_min below clip_max in the reference SCT model");
                if (minimum != null && (!minimum.equals(setting) || lower != lo || upper != hi))
                    throw new IOException("Use one min_variance and one clipping range for the entire SCT model");
                minimum = setting;
                lower = lo;
                upper = hi;
            }
        }
        pin.check();
        if (genes.isEmpty()) throw new IOException("No reference SCT model coefficients supplied");
        return new Model(genes, minimum, lower, upper);
    }

    private static double[] readDepths(Matrix counts, Pin pin) throws IOException {
        var depths = new HashMap<String,Long>();
        try (var table = open(pin.path(), TSV, "cell", "umi")) {
            if (!table.getHeaderNames().equals(List.of("cell", "umi")))
                throw new IOException("Expected depth columns cell and umi");
            for (var row : table) {
                String cell = id(row, "cell");
                double depth = number(field(row, "umi"), "umi");
                if (depth <= 0 || depth > MAX_EXACT_COUNT || depth != Math.rint(depth))
                    throw new IOException("Expected positive integer UMI depth for " + cell);
                if (depths.put(cell, (long) depth) != null) throw new IOException("Duplicate UMI depth for " + cell);
            }
        }
        pin.check();
        double[] logDepth = new double[counts.ids().size()];
        for (int i = 0; i < logDepth.length; i++) {
            String cell = counts.ids().get(i);
            Long depth = depths.remove(cell);
            if (depth == null) throw new IOException("Missing full UMI depth for " + cell);
            long remaining = depth;
            for (double value : counts.data()[i]) {
                if (!Double.isFinite(value) || value < 0 || value != Math.rint(value))
                    throw new IOException("Expected nonnegative integer UMI counts for " + cell);
                if (value > remaining) throw new IOException("Counts exceed the full UMI depth for " + cell);
                remaining -= (long) value;
            }
            logDepth[i] = Math.log10(depth);
        }
        if (!depths.isEmpty()) throw new IOException("Unexpected UMI depth for " + depths.keySet().iterator().next());
        return logDepth;
    }

    private static String id(CSVRecord row, String column) throws IOException {
        String value = field(row, column);
        if (!value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use unpadded " + column + " IDs without control characters");
        return value;
    }
}
