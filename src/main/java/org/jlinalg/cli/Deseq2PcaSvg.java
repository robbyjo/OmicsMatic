/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/** Sample PCA with equal units on both axes. Coordinates are never jittered. */
final class Deseq2PcaSvg {
    private Deseq2PcaSvg() {}

    private static final String[] PALETTE = {
        "#0072B2", "#D55E00", "#008564", "#B55791", "#E69F00", "#4FA9CF", "#5846A3", "#393F47"
    };

    static void write(Path file, List<String> samples, List<String> groups, double[][] scores,
                      double[] fractions, int x, int y) throws IOException {
        int n = samples.size();
        if (n == 0 || groups.size() != n || scores.length != n || x == y || x < 1 || y < 1
                || Math.max(x, y) > fractions.length)
            throw new IOException("Check PCA sample, group and component dimensions");
        String horizontal = axis(x, fractions[x - 1]), vertical = axis(y, fractions[y - 1]);
        Map<String, String> colors = new LinkedHashMap<>();
        double extent = 0;
        int longest = 0;
        for (int i = 0; i < n; i++) {
            if (scores[i].length < Math.max(x, y))
                throw new IOException("Missing requested PCA coordinates for sample " + (i + 1));
            extent = Math.max(extent, Math.max(Math.abs(scores[i][x - 1]), Math.abs(scores[i][y - 1])));
            String group = groups.get(i);
            if (!colors.containsKey(group)) {
                colors.put(group, color(colors.size()));
                longest = Math.max(longest, group.codePointCount(0, group.length()));
            }
        }
        if (!Double.isFinite(extent)) throw new IOException("PCA coordinates must be finite");
        if (extent == 0) extent = 1;
        int width = 756 + Math.max(138, 14 * Math.min(28, longest));
        int height = Math.max(680, 132 + 26 * colors.size());
        try (Writer w = Files.newBufferedWriter(file, StandardOpenOption.CREATE_NEW)) {
            w.write(String.format(Locale.ROOT, """
                    <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" role="img" aria-labelledby="title desc">
                    <title id="title">Sample PCA</title>
                    <desc id="desc">%d samples, %d groups. Horizontal axis %s. Vertical axis %s. Points may overlap.</desc>
                    <rect width="100%%" height="100%%" fill="white"/>
                    <g font-family="sans-serif" fill="#193047" font-size="14">
                    <text x="126" y="46" font-size="23" font-weight="bold">Sample PCA</text>
                    <text x="646" y="46" text-anchor="end" fill="#425d72">%d samples</text>
                    <rect x="126" y="78" width="520" height="520" rx="4" fill="#f6f9fc" stroke="#dce5ed"/>
                    <text x="386" y="654" text-anchor="middle" font-size="16">%s</text>
                    <text transform="translate(27 338) rotate(-90)" text-anchor="middle" font-size="16">%s</text>
                    """, width, height, n, colors.size(), horizontal, vertical, n, horizontal, vertical));
            grid(w, extent);
            w.write("<g id=\"samples\" stroke=\"white\" stroke-width=\"1\" fill-opacity=\"0.87\">\n");
            for (int i = 0; i < n; i++) {
                double cx = 386 + 240 * (scores[i][x - 1] / extent);
                double cy = 338 - 240 * (scores[i][y - 1] / extent);
                String group = groups.get(i);
                w.write("<circle cx=\"" + cx + "\" cy=\"" + cy + "\" r=\"5\" fill=\"" + colors.get(group)
                        + "\"><title>" + xml(samples.get(i)) + " · " + xml(group) + "</title></circle>\n");
            }
            w.write("</g>\n<g id=\"legend\" transform=\"translate(700 94)\">\n");
            w.write("<text font-weight=\"bold\" font-size=\"16\">Groups</text>\n");
            int row = 0;
            for (var entry : colors.entrySet()) {
                String label = entry.getKey();
                String shortLabel = label.codePointCount(0, label.length()) <= 28 ? label
                        : label.substring(0, label.offsetByCodePoints(0, 27)) + "…";
                w.write("<g transform=\"translate(0 " + (32 + row++ * 26) + ")\"><title>" + xml(label)
                        + "</title><rect y=\"-11\" width=\"13\" height=\"13\" rx=\"3\" fill=\"" + entry.getValue()
                        + "\"/><text x=\"23\" xml:space=\"preserve\">" + xml(shortLabel) + "</text></g>\n");
            }
            w.write("</g></g></svg>\n");
        }
    }

    private static void grid(Writer w, double extent) throws IOException {
        w.write("<g font-size=\"12\" fill=\"#425d72\">\n");
        for (int i = -2; i <= 2; i++) {
            double value = extent * (0.5 * i);
            if (i != 0 && value == 0) continue;
            int x = 386 + 120 * i, y = 338 - 120 * i;
            String tick = value == Math.rint(value) && Math.abs(value) < 100000
                    ? Long.toString((long) value) : String.format(Locale.ROOT, "%.3g", value);
            w.write("<path d=\"M" + x + " 78v520 M126 " + y + "h520\" stroke=\""
                    + (i == 0 ? "#9fb2c4" : "#dce5ed") + "\"/>\n");
            w.write("<text x=\"" + x + "\" y=\"620\" text-anchor=\"middle\">" + tick + "</text>\n");
            w.write("<text x=\"116\" y=\"" + (y + 4) + "\" text-anchor=\"end\">" + tick + "</text>\n");
        }
        w.write("</g>\n");
    }

    private static String axis(int pc, double fraction) {
        return "PC" + pc + (Double.isNaN(fraction) ? " (variance undefined)"
                : " (" + (int) Math.rint(100 * fraction) + "% variance)");
    }

    private static String color(int index) {
        if (index < PALETTE.length) return PALETTE[index];
        return "hsl(" + (index * 137.508 % 360) + ",62%," + (36 + 10 * (index % 3)) + "%)";
    }

    private static String xml(String text) throws IOException {
        if (text.codePoints().anyMatch(c -> c < 32 && c != 9 && c != 10 && c != 13
                || c >= 0xd800 && c <= 0xdfff || c == 0xfffe || c == 0xffff))
            throw new IOException("Remove XML-incompatible characters from sample or group labels");
        return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;").replace("\r", "&#13;");
    }
}
