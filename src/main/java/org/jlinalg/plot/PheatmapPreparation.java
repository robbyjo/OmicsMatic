package org.jlinalg.plot;

import java.util.Arrays;
import java.util.Locale;
import java.util.stream.IntStream;

/** Numeric matrix, color bins and R-style hierarchical trees used by pheatmap. */
public final class PheatmapPreparation {
    private static final String[] RD_YL_BU = {
        "#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF", "#FEE090", "#FC8D59", "#D73027"
    };

    private PheatmapPreparation() {}

    /** Negative children are one-based input leaves, positive children are one-based merges. */
    public record Tree(int[][] merge, double[] height, int[] order) {}
    /** Orders index the original matrix from zero. Values and colors are already ordered. */
    public record Result(double[][] values, String[][] colors, int[] rowOrder, int[] columnOrder,
                         Tree rowTree, Tree columnTree, double[] breaks, String[] palette) {}

    public static Result prepare(double[][] matrix, String scale, boolean clusterRows,
                                 boolean clusterColumns, String rowDistance, String columnDistance,
                                 String linkage, String[] colors, double[] breaks, String naColor) {
        if (matrix == null || matrix.length == 0 || matrix[0] == null || matrix[0].length == 0)
            throw new IllegalArgumentException("A nonempty numeric matrix is required");
        int rows = matrix.length, cols = matrix[0].length;
        double[][] values = new double[rows][];
        for (int i = 0; i < rows; i++) {
            if (matrix[i] == null || matrix[i].length != cols)
                throw new IllegalArgumentException("Matrix rows have different lengths");
            values[i] = matrix[i].clone();
            for (double v : values[i]) if (Double.isInfinite(v))
                throw new IllegalArgumentException("Infinite expression value in row " + (i + 1));
        }
        switch (scale) {
            case "row" -> { for (double[] row : values) standardize(row); }
            case "column" -> {
                values = transpose(values);
                for (double[] column : values) standardize(column);
                values = transpose(values);
            }
            case "none" -> {}
            default -> throw new IllegalArgumentException("Scale must be none, row or column");
        }
        String[] palette = colors == null ? colorRamp(RD_YL_BU, 100) : colors.clone();
        if (palette.length == 0 || Arrays.stream(palette).anyMatch(c -> c == null || c.isBlank()))
            throw new IllegalArgumentException("Supply at least one nonblank color");
        if (naColor == null || naColor.isBlank()) throw new IllegalArgumentException("Missing NA color");
        double[] cuts = breaks == null ? autoBreaks(values, palette.length, !scale.equals("none"))
                                       : breaks.clone();
        if (cuts.length != palette.length + 1)
            throw new IllegalArgumentException("Breaks must have one more entry than the color palette");
        for (int b = 1; b < cuts.length; b++) {
            if (!(cuts[b] > cuts[b-1]))
                throw new IllegalArgumentException("Color breaks must be strictly increasing; supply explicit breaks for a constant matrix");
        }
        Tree rowTree = clusterRows ? PheatmapClustering.cluster(values, rowDistance, linkage) : null;
        Tree colTree = clusterColumns ? PheatmapClustering.cluster(transpose(values), columnDistance, linkage) : null;
        int[] rowOrder = rowTree == null ? IntStream.range(0, rows).toArray() : rowTree.order();
        int[] colOrder = colTree == null ? IntStream.range(0, cols).toArray() : colTree.order();
        double[][] ordered = new double[rows][cols];
        String[][] fills = new String[rows][cols];
        for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) {
            double v = values[rowOrder[i]][colOrder[j]];
            ordered[i][j] = v;
            fills[i][j] = Double.isNaN(v) ? naColor : palette[bin(v, cuts)];
        }
        return new Result(ordered, fills, rowOrder, colOrder, rowTree, colTree, cuts, palette);
    }

    private static int bin(double v, double[] cuts) {
        int lo = 0, hi = cuts.length - 1;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (v <= cuts[mid]) hi = mid; else lo = mid + 1;
        }
        return Math.max(0, lo - 1);
    }

    private static double[] autoBreaks(double[][] x, int bins, boolean centered) {
        double lo = Double.POSITIVE_INFINITY, hi = Double.NEGATIVE_INFINITY;
        for (double[] row : x) for (double v : row) if (!Double.isNaN(v)) {
            lo = Math.min(lo, v);
            hi = Math.max(hi, v);
        }
        if (!Double.isFinite(lo))
            throw new IllegalArgumentException("Cannot generate color breaks without finite matrix values");
        if (centered) { hi = Math.max(Math.abs(lo), Math.abs(hi)); lo = -hi; }
        double[] result = new double[bins + 1];
        double step = (hi - lo) / bins;
        for (int i = 0; i < bins; i++) result[i] = lo + i * step;
        result[bins] = hi;
        return result;
    }

    private static void standardize(double[] x) {
        int n = 0;
        for (double v : x) if (!Double.isNaN(v)) n++;
        double mean = mean(x, n);
        double squares = 0;
        for (double v : x) if (!Double.isNaN(v)) squares += (v - mean) * (v - mean);
        double sd = Math.sqrt(squares / (n - 1));
        for (int i = 0; i < x.length; i++) x[i] = (x[i] - mean) / sd;
    }

    static double mean(double[] x, int n) {
        if (n == 0) return Double.NaN;
        double mean = 0;
        for (double v : x) if (!Double.isNaN(v)) mean += v;
        mean /= n;
        double correction = 0;
        for (double v : x) if (!Double.isNaN(v)) correction += v - mean;
        return mean + correction / n;
    }

    private static double[][] transpose(double[][] matrix) {
        double[][] t = new double[matrix[0].length][matrix.length];
        for (int i = 0; i < matrix.length; i++)
            for (int j = 0; j < t.length; j++) t[j][i] = matrix[i][j];
        return t;
    }

    /** R colorRampPalette RGB interpolation for six-digit RGB stops, with integer truncation. */
    public static String[] colorRamp(String[] stops, int bins) {
        if (stops == null || stops.length == 0 || bins < 1)
            throw new IllegalArgumentException("Supply RGB stops and a positive number of colors");
        int[] rgb = new int[stops.length];
        for (int i = 0; i < stops.length; i++) {
            if (stops[i] == null || !stops[i].matches("#[0-9a-fA-F]{6}"))
                throw new IllegalArgumentException("RGB ramp stops must use #RRGGBB");
            rgb[i] = Integer.parseInt(stops[i].substring(1), 16);
        }
        String[] out = new String[bins];
        if (stops.length == 1) {
            Arrays.fill(out, stops[0].toUpperCase(Locale.ROOT));
            return out;
        }
        int segment = 0;
        for (int i = 0; i < bins; i++) {
            double p = fraction(i, bins);
            while (segment + 1 < rgb.length - 1 && p > fraction(segment + 1, rgb.length)) segment++;
            int next = Math.min(segment + 1, rgb.length - 1);
            double a = fraction(segment, rgb.length), b = fraction(next, rgb.length);
            int color = 0;
            for (int shift = 16; shift >= 0; shift -= 8) {
                double left = ((rgb[segment] >> shift) & 255) / 255.0;
                double right = ((rgb[next] >> shift) & 255) / 255.0;
                double y = p == b ? right : p == a ? left : left + (right - left) * ((p - a) / (b - a));
                color = (color << 8) | (int)(255 * Math.max(0, Math.min(1, y)));
            }
            out[i] = String.format(Locale.ROOT, "#%06X", color);
        }
        return out;
    }

    private static double fraction(int index, int size) {
        if (size == 1) return 0;
        return index == size - 1 ? 1 : index * (1.0 / (size - 1));
    }
}
