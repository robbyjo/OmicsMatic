/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;

/** Seurat 5.3.1/5.6.0 DotPlot statistics for supplied group order, without splits or clustering. */
final class SeuratDotPlot {
    private SeuratDotPlot() {}

    record Options(boolean scale, double dotMin, double colMin, double colMax, double dotScale,
                   boolean radius, double scaleMin, double scaleMax) {}

    /** Means are on the linear scale and fractions are the proportions above zero. */
    static void write(Path dir, List<String> genes, List<String> groups, double[][] mean,
                      double[][] fraction, Options options, List<String> warnings) throws IOException {
        checkLabels(genes, "gene");
        checkLabels(groups, "group");
        checkOptions(options);
        Path svg = dir.resolve("dotplot.svg");
        if (Files.exists(svg, LinkOption.NOFOLLOW_LINKS)
                || Files.exists(dir.resolve("dots.tsv"), LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Dot plot outputs already exist. Use a new analysis directory");
        int n = genes.size(), k = groups.size();
        if (mean == null || fraction == null || mean.length != n || fraction.length != n)
            throw new IOException("Require one mean and fraction row per gene");
        boolean scale = options.scale && k > 1;
        if (k == 1) warnings.add("Only one identity is present. The color values are unscaled log1p means.");
        else if (scale && k < 5)
            warnings.add("Scaling with fewer than five groups can exaggerate differences. Inspect avg.exp in dots.tsv.");
        double[][] colors = new double[n][k];
        Range colorRange = new Range(), percentages = new Range();
        int constant = 0;
        for (int g = 0; g < n; g++) {
            if (mean[g] == null || mean[g].length != k || fraction[g] == null || fraction[g].length != k)
                throw new IOException("Require exactly one mean and fraction per group for each gene");
            for (int j = 0; j < k; j++) {
                double x = mean[g][j], p = fraction[g][j];
                if (p < options.dotMin && (Double.isFinite(options.scaleMin) || Double.isFinite(options.scaleMax)))
                    throw new IOException("Seurat cannot clip sizes after dot-min creates missing percentages. "
                            + "Remove --scale-min and --scale-max or set --dot-min 0");
                if (!Double.isFinite(x) || x <= -1 || !(p >= 0 && p <= 1))
                    throw new IOException("Require finite means greater than -1 and detection fractions in [0,1]");
                colors[g][j] = Math.log1p(x);
                percentages.include(percent(p, options));
            }
            if (scale && !standardize(colors[g], options)) constant++;
            // A suppressed point still contributes its expression to the color scale.
            for (double x : colors[g]) colorRange.include(x);
        }
        if (constant > 0)
            warnings.add("Expression is constant across groups for " + constant
                    + " gene(s). Their scaled values are NaN and their visible dots are gray. Inspect avg.exp.");
        if (percentages.empty())
            warnings.add("All dots are below dot.min. Check the detection fractions and requested display threshold.");
        else {
            if (!Double.isNaN(options.scaleMin)) percentages.min = options.scaleMin;
            if (!Double.isNaN(options.scaleMax)) percentages.max = options.scaleMax;
        }
        try (var table = VariantScoreAnalysis.output(dir, "dots.tsv",
                "gene", "group", "avg.exp", "pct.exp", "avg.exp.scaled")) {
            for (int j = 0; j < k; j++) {
                for (int g = 0; g < n; g++) {
                    double p = percent(fraction[g][j], options);
                    table.printRecord(genes.get(g), groups.get(j), mean[g][j],
                            Double.isNaN(p) ? "NA" : Double.toString(p), colors[g][j]);
                }
            }
        }
        try (Writer out = Files.newBufferedWriter(svg, StandardOpenOption.CREATE_NEW)) {
            draw(out, genes, groups, colors, fraction, options, scale, constant, colorRange, percentages);
        }
    }

    static void checkOptions(Options o) throws IOException {
        if (o == null || !(o.dotMin >= 0 && o.dotMin <= 1)
                || !Double.isFinite(o.colMin) || !Double.isFinite(o.colMax) || o.colMin > o.colMax
                || !(o.dotScale > 0) || !Double.isFinite(o.dotScale)
                || !percentLimit(o.scaleMin) || !percentLimit(o.scaleMax) || o.scaleMin > o.scaleMax)
            throw new IOException("Use dot.min in [0,1], positive finite dot.scale, ordered finite color limits "
                    + "and ordered percent limits in [0,100] or omit them");
    }

    private static boolean percentLimit(double value) {
        return Double.isNaN(value) || (value >= 0 && value <= 100);
    }

    private static void checkLabels(List<String> labels, String axis) throws IOException {
        if (labels == null || labels.isEmpty()) throw new IOException("Supply at least one " + axis);
        var seen = new HashSet<String>();
        for (String s : labels) {
            if (s == null || s.isBlank() || !seen.add(s) || s.codePoints().anyMatch(c ->
                    Character.isISOControl(c) || (c >= 0xd800 && c <= 0xdfff) || c == 0xfffe || c == 0xffff))
                throw new IOException("Supply distinct nonblank " + axis + " names without control characters");
        }
    }

    private static double percent(double p, Options o) {
        if (p < o.dotMin) return Double.NaN;
        p *= 100;
        if (p < o.scaleMin) p = o.scaleMin;
        if (p > o.scaleMax) p = o.scaleMax;
        return p;
    }

    /** R scale(log1p(avg.exp)), then MinMax. A zero standard deviation leaves 0/0. */
    private static boolean standardize(double[] x, Options o) throws IOException {
        boolean same = true;
        double sum = 0, deficit = 0;
        for (double v : x) {
            if (v != x[0]) same = false;
            double term = v - deficit, next = sum + term;
            deficit = (next - sum) - term;
            sum = next;
        }
        if (same) {
            Arrays.fill(x, Double.NaN);
            return false;
        }
        double center = sum / x.length;
        double squares = 0;
        for (int i = 0; i < x.length; i++) {
            x[i] -= center;
            squares += x[i] * x[i];
        }
        double sd = Math.sqrt(squares / (x.length - 1));
        if (!(sd > 0) || !Double.isFinite(sd))
            throw new IOException("Cannot resolve the sample standard deviation. Check expression units and range");
        for (int i = 0; i < x.length; i++)
            x[i] = Math.min(o.colMax, Math.max(o.colMin, x[i] / sd));
        return true;
    }

    private static final class Range {
        double min = Double.POSITIVE_INFINITY;
        double max = Double.NEGATIVE_INFINITY;
        void include(double x) {
            if (!Double.isNaN(x)) {
                min = Math.min(min, x);
                max = Math.max(max, x);
            }
        }
        boolean empty() { return min > max; }
        double relative(double x) { return max == min ? .5 : (x - min) / (max - min); }
    }

    private static final String UNDEFINED = "#7F7F7F";

    private static double radius(double position, boolean byRadius, double maxRadius) {
        return maxRadius * (byRadius ? position : Math.sqrt(position));
    }

    private static void draw(Writer out, List<String> genes, List<String> groups,
                             double[][] colors, double[][] fraction, Options o, boolean scale,
                             int constant, Range legend, Range pct) throws IOException {
        var palette = new ComplexHeatmapPalette(new double[]{0, 1}, new String[]{"#D3D3D3", "#0000FF"});
        int ng = genes.size(), nk = groups.size();
        // dot.scale is in millimetres. SVG's CSS reference resolution is 96 px/in.
        double maxRadius = o.dotScale * (96 / 50.8);
        double pitch = Math.max(37, 2 * maxRadius + 12);
        double left = 64 + labelWidth(groups), top = 94;
        double step = Math.max(pitch, 310.0 / ng);
        double row = Math.max(pitch, 175.0 / nk);
        double right = left + step * ng, bottom = top + row * nk;
        boolean vertical = labelWidth(genes) + 10 > step;
        double geneY = bottom + (vertical ? labelWidth(genes) + 43 : 55);
        double keyX = right + 46, width = keyX + Math.max(234, 2 * maxRadius + 125);
        double keyStep = Math.max(35, 2 * maxRadius + 10);
        double height = Math.max(geneY + 30, top + 216 + keyStep * 4);
        if (!Double.isFinite((width + height) * 1000)) throw new IOException("Reduce dot.scale to a finite display size");
        String title = "Gene expression across groups";
        String colorTitle = scale ? "Scaled expression" : "Average expression";
        out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" aria-labelledby=\"title desc\""
                + " width=\"" + px(width) + "\" height=\"" + px(height) + "\" viewBox=\"0 0 "
                + px(width) + " " + px(height) + "\">\n<title id=\"title\">" + title + "</title>\n"
                + "<desc id=\"desc\">Dot " + (o.radius ? "radius" : "area")
                + " represents percent expressed. Color represents "
                + (scale ? "a per-gene z score of log1p mean expression." : "log1p mean expression.")
                + " Dots below the detection threshold are omitted.</desc>\n"
                + "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
                + "<g font-family=\"Arial, Helvetica, sans-serif\" fill=\"#1B2940\">\n");
        label(out, 32, 39, title, 23, "start", true);
        label(out, 32, 65, ng + (ng == 1 ? " gene" : " genes") + "   ·   " + nk
                + (nk == 1 ? " group" : " groups") + "   ·   Detection threshold "
                + tick(100 * o.dotMin) + "%", 13, "start", false);
        out.write("<path d=\"M32 78 H" + px(width - 32) + "\" stroke=\"#CAD4E0\"/>\n");
        for (int g = 0; g < ng; g++) {
            double x = left + (g + .5) * step;
            out.write("<path d=\"M" + px(x) + " " + px(top) + " V" + px(bottom)
                    + "\" stroke=\"#E8EDF4\"/>\n");
            if (vertical) rotated(out, x + 4, bottom + 13, genes.get(g), "end");
            else label(out, x, bottom + 23, genes.get(g), 13, "middle", false);
        }
        for (int j = 0; j < nk; j++) {
            double y = bottom - (j + .5) * row;
            out.write("<path d=\"M" + px(left) + " " + px(y) + " H" + px(right)
                    + "\" stroke=\"#E8EDF4\"/>\n");
            label(out, left - 13, y + 4, groups.get(j), 13, "end", false);
        }
        out.write("<path d=\"M" + px(left) + " " + px(top) + " V" + px(bottom)
                + " H" + px(right) + "\" fill=\"none\" stroke=\"#8999AC\"/>\n");
        rotated(out, 27, (top + bottom) / 2, "Groups", "middle");
        label(out, (left + right) / 2, geneY, "Genes", 14, "middle", true);
        for (int j = 0; j < nk; j++) {
            for (int g = 0; g < ng; g++) {
                double p = percent(fraction[g][j], o);
                if (Double.isNaN(p)) continue;
                double value = colors[g][j];
                String fill = Double.isNaN(value) ? UNDEFINED : palette.color(legend.relative(value));
                double r = radius(pct.relative(p), o.radius, maxRadius);
                circle(out, "dot", left + (g + .5) * step, bottom - (j + .5) * row, r, fill,
                        genes.get(g) + " · " + groups.get(j) + " · " + tick(p)
                                + "% expressed · " + (Double.isNaN(value) ? "undefined" : tick(value)));
            }
        }
        drawKey(out, keyX, top + 17, legend, pct, scale, colorTitle, constant, palette,
                maxRadius, keyStep, o.radius);
        out.write("</g>\n</svg>\n");
    }

    private static void drawKey(Writer out, double x, double y, Range values, Range pct, boolean scale,
                                String title, int constant, ComplexHeatmapPalette palette,
                                double maxRadius, double step, boolean byRadius) throws IOException {
        label(out, x, y, title, 15, "start", true);
        label(out, x, y + 21, scale ? "Within-gene z score" : "log1p of group mean", 12, "start", false);
        if (!values.empty()) {
            out.write("<defs><linearGradient id=\"expression\">\n");
            for (int i = 0; i <= 20; i++) {
                double f = values.min == values.max ? .5 : i / 20.0;
                out.write("<stop offset=\"" + (5 * i) + "%\" stop-color=\"" + palette.color(f) + "\"/>\n");
            }
            out.write("</linearGradient></defs>\n<rect x=\"" + px(x) + "\" y=\"" + px(y + 33)
                    + "\" width=\"180\" height=\"12\" rx=\"2\" fill=\"url(#expression)\"/>\n");
            if (values.min == values.max) label(out, x + 90, y + 64, tick(values.min), 12, "middle", false);
            else {
                label(out, x, y + 64, tick(values.min), 12, "start", false);
                label(out, x + 180, y + 64, tick(values.max), 12, "end", false);
            }
        }
        if (constant > 0) {
            circle(out, "key", x + 6, y + 87, 5, UNDEFINED, "Zero variance");
            label(out, x + 19, y + 91, "Constant across groups", 12, "start", false);
        }
        label(out, x, y + 129, "Percent expressed", 15, "start", true);
        if (pct.empty()) {
            label(out, x, y + 153, "No values pass dot.min", 12, "start", false);
            return;
        }
        label(out, x, y + 151, (byRadius ? "Radius" : "Area") + "  ·  " + tick(pct.min) + "–"
                + tick(pct.max) + "%", 12, "start", false);
        int count = pct.min == pct.max ? 1 : 4;
        for (int i = 0; i < count; i++) {
            double f = count == 1 ? .5 : (i + 1) / 4.0;
            String text = tick(pct.min + f * (pct.max - pct.min)) + "%";
            double cy = y + 164 + (i + .5) * step;
            circle(out, "key", x + maxRadius, cy, radius(f, byRadius, maxRadius), "#475E7F", text);
            label(out, x + 2 * maxRadius + 14, cy + 4, text, 13, "start", false);
        }
    }

    private static double labelWidth(List<String> labels) {
        return labels.stream().mapToInt(s -> s.codePointCount(0, s.length())).max().orElseThrow() * 13.0;
    }

    private static void circle(Writer out, String kind, double x, double y, double r,
                               String fill, String title) throws IOException {
        out.write("<circle class=\"" + kind + "\" cx=\"" + px(x) + "\" cy=\"" + px(y)
                + "\" r=\"" + px(r) + "\" fill=\"" + fill + "\"><title>" + xml(title) + "</title></circle>\n");
    }

    private static void label(Writer out, double x, double y, String text, int size,
                              String anchor, boolean bold) throws IOException {
        out.write("<text x=\"" + px(x) + "\" y=\"" + px(y) + "\" font-size=\"" + size
                + "\" text-anchor=\"" + anchor + "\"" + (bold ? " font-weight=\"bold\"" : "")
                + ">" + xml(text) + "</text>\n");
    }

    private static void rotated(Writer out, double x, double y, String text, String anchor) throws IOException {
        out.write("<text transform=\"translate(" + px(x) + " " + px(y) + ") rotate(-90)\" font-size=\"13\""
                + " text-anchor=\"" + anchor + "\">" + xml(text) + "</text>\n");
    }

    private static String xml(String s) {
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;");
    }

    private static String px(double value) {
        return Double.toString(Math.rint(value * 1000) / 1000);
    }

    private static String tick(double x) {
        if (x != 0 && Math.abs(x) < .001) return String.format(Locale.ROOT, "%.3e", x);
        return BigDecimal.valueOf(x).round(new MathContext(4)).stripTrailingZeros().toPlainString();
    }
}
