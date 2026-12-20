/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import org.jlinalg.plot.PheatmapPreparation;

/** Displays an already ordered matrix. Row labels may be sparse, but every cell retains its identity. */
final class SeuratHeatmapSvg {
    private SeuratHeatmapSvg() {}

    private static final int MARGIN = 28, GAP = 10, BAR = 300;
    private static final String NA = "#BDBDBD";

    static void write(Path dir, String profile, List<String> genes, List<String> groups, double[][] values,
                      String[] labels, boolean[] gapAfter) throws IOException {
        int rows = genes.size(), cols = groups.size();
        if (rows == 0 || cols == 0 || values.length != rows || labels.length != rows || gapAfter.length != rows)
            throw new IOException("Check heatmap dimensions, labels and row gaps");
        String title = switch (profile) {
            case "heart" -> "Heart expression";
            case "positional" -> "Positional accessibility";
            case "granular" -> "Granular accessibility";
            default -> throw new IOException("Unknown heatmap profile");
        };
        boolean heart = profile.equals("heart");
        double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
        int gaps = 0, spacing = rows, last = -rows;
        for (int i = 0; i < rows; i++) {
            if (values[i].length != cols) throw new IOException("Check heatmap columns at row " + (i + 1));
            for (double v : values[i]) {
                if (Double.isInfinite(v)) throw new IOException("Infinite heatmap value at row " + (i + 1));
                if (!Double.isNaN(v)) {
                    low = Math.min(low, v);
                    high = Math.max(high, v);
                }
            }
            if (gapAfter[i] && i + 1 < rows) gaps++;
            if (!labels[i].isBlank()) {
                spacing = Math.min(spacing, i - last);
                last = i;
            }
        }
        Scale scale = heart ? expression(low, high) : accessibility(profile.equals("positional") ? 9 : 7);
        int cw = Math.max(18, Math.min(76, 460 / cols));
        // Allow zoomable dense plots without compressing adjacent text into the same line.
        int rh = Math.max((18 + spacing - 1) / spacing, Math.max(5, Math.min(30, 260 / rows)));
        int top = 148 + groups.stream().mapToInt(SeuratHeatmapSvg::space).max().orElse(0);
        int right = MARGIN + cw * cols;
        int width = Math.max(540, right + 14 + Arrays.stream(labels).mapToInt(SeuratHeatmapSvg::space).max().orElse(0) + MARGIN);
        int height = top + rh * rows + GAP * gaps + MARGIN;
        try (var w = Files.newBufferedWriter(dir.resolve("heatmap.svg"), StandardOpenOption.CREATE_NEW)) {
            w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" aria-labelledby=\"title desc\""
                    + " width=\"" + width + "\" height=\"" + height + "\" viewBox=\"0 0 " + width + " " + height
                    + "\" font-family=\"Arial, sans-serif\" font-size=\"13\" fill=\"#173046\" data-profile=\"" + profile + "\">\n");
            w.write("<title id=\"title\">" + title + "</title>\n<desc id=\"desc\">" + rows + " rows and " + cols
                    + " groups in display order. Hover over a cell for the feature, group and value. Gray indicates missing values.</desc>\n");
            w.write("<rect width=\"100%\" height=\"100%\" fill=\"#FFFFFF\"/>\n");
            w.write("<text x=\"28\" y=\"38\" font-size=\"23\" font-weight=\"bold\">" + title + "</text>\n");
            w.write("<text x=\"" + (width - MARGIN) + "\" y=\"38\" text-anchor=\"end\" fill=\"#476176\">"
                    + rows + (heart ? " genes" : " peaks") + " · " + cols + " groups</text>\n");
            scale.legend(w, heart);
            String[] names = new String[cols];
            for (int j = 0; j < cols; j++) {
                names[j] = xml(groups.get(j));
                int x = MARGIN + j * cw + cw / 2 + 4;
                w.write("<text data-column=\"" + (j + 1) + "\" transform=\"translate(" + x + " " + (top - 10)
                        + ") rotate(-90)\">" + names[j] + "</text>\n");
            }
            int y = top;
            w.write("<g id=\"matrix\" shape-rendering=\"crispEdges\">\n");
            for (int i = 0; i < rows; i++) {
                String feature = xml(genes.get(i));
                w.write("<g data-row=\"" + (i + 1) + "\" data-gene=\"" + feature + "\" data-gap-after=\"" + gapAfter[i] + "\">\n");
                for (int j = 0; j < cols; j++) {
                    double value = values[i][j];
                    String number = Double.isNaN(value) ? "NA" : Double.toString(value);
                    w.write("<rect x=\"" + (MARGIN + j * cw) + "\" y=\"" + y + "\" width=\"" + cw
                            + "\" height=\"" + rh + "\" fill=\"" + scale.color(value) + "\" data-column=\""
                            + (j + 1) + "\" data-row=\"" + (i + 1) + "\" data-group=\"" + names[j] + "\" data-value=\"" + number + "\"><title>"
                            + feature + " · " + names[j] + " · " + number + "</title></rect>\n");
                }
                if (!labels[i].isBlank())
                    w.write("<text x=\"" + (right + 12) + "\" y=\"" + (y + rh / 2 + 4) + "\">" + xml(labels[i]) + "</text>\n");
                w.write("</g>\n");
                y += rh + (gapAfter[i] ? GAP : 0);
            }
            w.write("</g>\n</svg>\n");
        }
    }

    private static int space(String s) {
        return s.codePointCount(0, s.length()) * 13;
    }

    private static String xml(String s) throws IOException {
        if (s.codePoints().anyMatch(c -> c >= 0xD800 && c <= 0xDFFF))
            throw new IOException("Invalid Unicode in heatmap label");
        return ComplexHeatmapSvg.esc(s).replace("'", "&apos;").replace("\n", "&#10;")
                .replace("\r", "&#13;").replace("\t", "&#9;");
    }

    private static Scale expression(double low, double high) {
        String[] reds = PheatmapPreparation.colorRamp(new String[]{
                "#FFF5F0", "#FEE0D2", "#FCBBA1", "#FC9272", "#FB6A4A", "#EF3B2C", "#CB181D", "#99000D"}, 25);
        if (!Double.isFinite(low)) return new Scale(new String[]{NA}, new double[]{Double.NaN, Double.NaN});
        if (low == high) return new Scale(new String[]{reds[12]}, new double[]{low, high});
        double[] cuts = new double[26];
        double step = (high - low) / 25;
        for (int i = 0; i < 25; i++)
            cuts[i] = Double.isFinite(step) ? low + i * step : low * (1 - i / 25.0) + high * (i / 25.0);
        cuts[25] = high;
        return new Scale(reds, cuts);
    }

    private static Scale accessibility(int maximum) {
        String[] palette = new String[100];
        System.arraycopy(PheatmapPreparation.colorRamp(new String[]{"#0000FF", "#FFFFFF"}, 50), 0, palette, 0, 50);
        System.arraycopy(PheatmapPreparation.colorRamp(new String[]{"#FFFFFF", "#FF0000"}, 50), 0, palette, 50, 50);
        double[] cuts = new double[101];
        for (int i = 0; i < 50; i++) {
            cuts[i] = -1 + i * (1.0 / 50);
            cuts[i + 50] = i * (maximum / 50.0);
        }
        cuts[100] = maximum;
        return new Scale(palette, cuts);
    }

    private record Scale(String[] colors, double[] cuts) {
        // As in pheatmap, assign an exact boundary to the bin on its left and saturate outliers.
        String color(double v) {
            if (Double.isNaN(v)) return NA;
            int lo = 0, hi = colors.length;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (v <= cuts[mid]) hi = mid;
                else lo = mid + 1;
            }
            return colors[Math.max(0, lo - 1)];
        }

        void legend(Writer w, boolean heart) throws IOException {
            w.write("<g id=\"legend\" transform=\"translate(" + MARGIN + " 70)\">\n");
            w.write("<text font-weight=\"bold\">" + (heart ? "Scaled expression" : "Accessibility z score") + "</text>\n");
            int step = BAR / colors.length;
            for (int i = 0; i < colors.length; i++)
                w.write("<rect x=\"" + (i * step) + "\" y=\"10\" width=\"" + step
                        + "\" height=\"13\" fill=\"" + colors[i] + "\"/>\n");
            w.write("<rect x=\"334\" y=\"10\" width=\"13\" height=\"13\" fill=\"" + NA + "\"/>\n"
                    + "<text x=\"354\" y=\"21\">Missing</text>\n");
            if (colors.length == 1) tick(w, BAR / 2, "middle", cuts[0]);
            else {
                tick(w, 0, "start", cuts[0]);
                if (!heart) tick(w, BAR / 2, "middle", 0);
                tick(w, BAR, "end", cuts[colors.length]);
            }
            w.write("</g>\n");
        }

        private static void tick(Writer w, int x, String anchor, double value) throws IOException {
            String label = Double.isNaN(value) ? "NA" : value == Math.rint(value) && Math.abs(value) < 10000
                    ? Long.toString((long) value) : String.format(Locale.ROOT, "%.4g", value);
            w.write("<text x=\"" + x + "\" y=\"41\" text-anchor=\"" + anchor + "\">" + label + "</text>\n");
        }
    }
}
