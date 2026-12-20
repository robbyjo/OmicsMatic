/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.Locale;

/** Plot the supplied coloc grid directly, including any out-of-range source values. */
final class ColocPriorPlot {
    private ColocPriorPlot() { }

    private static final String[] NAME = {"H0  Neither", "H1  Trait 1 only", "H2  Trait 2 only",
            "H3  Distinct variants", "H4  Shared variant"};
    private static final String[] COLOR = {"#586476", "#8B4593", "#00767D", "#B44910", "#124CB0"};
    private static final String[] DASH = {"3 4", "9 4", "2 3", "9 4 2 4", "none"};
    private static final int LEFT = 110, RIGHT = 1030, HEIGHT = 208, STEP = 276;

    static void write(Path file, String label, String rule, double originalP12, double[] p12,
                      double[][] prior, double[][] posterior, boolean[] pass) throws IOException {
        int n = p12.length;
        if (n < 2 || n != posterior.length || n != pass.length || prior != null && n != prior.length
                || !(originalP12 > 0) || !Double.isFinite(originalP12))
            throw new IOException("Check the original p12 and the lengths of the sensitivity plot inputs");
        int passed = 0;
        for (int i = 0; i < n; i++) {
            if (!(p12[i] > 0) || !Double.isFinite(p12[i]) || i > 0 && p12[i] <= p12[i-1])
                throw new IOException("The sensitivity plot requires increasing positive p12 values");
            if (pass[i]) passed++;
        }
        var symbols = DecimalFormatSymbols.getInstance(Locale.ROOT);
        var xy = new DecimalFormat("0.###", symbols);
        var small = new DecimalFormat("0.###E0", symbols);
        double[] x = new double[n];
        double span = logRatio(p12[n-1], p12[0]);
        for (int i = 0; i < n; i++) x[i] = LEFT + (RIGHT - LEFT) * logRatio(p12[i], p12[0]) / span;
        // Preserve the resolution of the tested grid even when the original value lies outside it.
        boolean below = originalP12 < p12[0], above = originalP12 > p12[n-1];
        double marker = below ? LEFT - 12 : above ? RIGHT + 12 :
                LEFT + (RIGHT - LEFT) * logRatio(originalP12, p12[0]) / span;
        int lastTop = 204 + (prior == null ? 0 : STEP);
        int bottom = lastTop + HEIGHT, height = bottom + 142;
        var svg = new StringBuilder();
        svg.append("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1120\" height=\"").append(height)
                .append("\" viewBox=\"0 0 1120 ").append(height).append("\"")
                .append("""
                     role="img" aria-labelledby="title desc" font-family="Arial, sans-serif"
                     font-size="15" fill="#173047">
                <title id="title">Colocalization prior sensitivity</title>
                <desc id="desc">The horizontal axis shows the shared per-variant prior p12 on a logarithmic scale.
                Green bands mark passing grid points. The dashed vertical guide marks the original prior.
                """).append(xml(label)).append(" / ").append(xml(rule)).append("</desc>\n")
                .append("""
                <rect width="100%" height="100%" fill="white"/>
                <text x="42" y="42" font-size="25" font-weight="bold">Colocalization prior sensitivity</text>
                """);
        text(svg, 1078, 41, "end", passed + " of " + n + " tested values passed");
        text(svg, 42, 72, "start", label);
        text(svg, 42, 97, "start", "Decision rule   " + rule);
        for (int h = 0; h < 5; h++) {
            int key = 42 + 208*h;
            svg.append("<path d=\"M").append(key).append(" 134 h35\" ").append(style(h)).append("/>\n");
            text(svg, key + 44, 139, "start", NAME[h]);
        }
        if (prior != null) panel(svg, "Prior", 204, x, p12, prior, pass, marker, xy, small);
        panel(svg, "Posterior", lastTop, x, p12, posterior, pass, marker, xy, small);
        // Use actual tested values for tick labels. Keep endpoints and omit overlapping interiors.
        double last = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < n; i++) {
            if (i != n-1 && (x[i] - last < 106 || RIGHT - x[i] < 106)) continue;
            last = x[i];
            svg.append("<path d=\"M").append(xy.format(x[i])).append(' ').append(bottom)
                    .append(" v6\" stroke=\"#7D93A3\"/>\n");
            text(svg, (int)Math.round(x[i]), bottom + 26, "middle", small.format(p12[i]));
        }
        text(svg, 570, bottom + 55, "middle", "Shared prior per variant (p12, log10 scale)");
        svg.append("<path d=\"M52 ").append(bottom + 72).append(" v24\" stroke=\"#293E54\" ")
                .append("stroke-width=\"2\" stroke-dasharray=\"5 3\"/>\n");
        text(svg, 68, bottom + 90, "start", "Original p12 = " + originalP12
                + (below ? " (below grid)" : above ? " (above grid)" : ""));
        svg.append("<rect x=\"552\" y=\"").append(bottom + 75)
                .append("\" width=\"26\" height=\"17\" fill=\"#D7F1DF\" stroke=\"#478969\"/>\n");
        text(svg, 589, bottom + 90, "start", "Passed the rule at the tested p12");
        text(svg, 42, bottom + 121, "start",
                "Shading reaches halfway to adjacent tests on the log scale. Only the tested values were evaluated.");
        Files.writeString(file, svg.append("</svg>\n"));
    }

    private static void panel(StringBuilder svg, String name, int top, double[] x, double[] p12,
                              double[][] values, boolean[] pass, double marker,
                              DecimalFormat xy, DecimalFormat small) throws IOException {
        double low = 0, high = 1;
        for (double[] row : values) {
            if (row == null || row.length != 5) throw new IOException(name + " plot requires H0 through H4");
            for (double value : row) {
                if (!Double.isFinite(value)) throw new IOException(name + " plot requires finite values");
                low = Math.min(low, value);
                high = Math.max(high, value);
            }
        }
        svg.append("<text x=\"42\" y=\"").append(top-22).append("\" font-size=\"18\" font-weight=\"bold\">")
                .append(name).append("</text>\n");
        if (low < 0 || high > 1) {
            svg.append("<g fill=\"#9B3B11\" font-weight=\"bold\">");
            text(svg, 1078, top-22, "end", "Review values outside [0, 1]. Source values retained.");
            svg.append("</g>\n");
        }
        svg.append("<rect x=\"90\" y=\"").append(top).append("\" width=\"960\" height=\"")
                .append(HEIGHT).append("\" fill=\"#F6F9FC\" stroke=\"#C5D3E0\"/>\n");
        for (int i = 0; i < x.length; i++) if (pass[i]) {
            double left = i == 0 ? 90 : (x[i-1] + x[i])/2;
            double right = i == x.length-1 ? 1050 : (x[i] + x[i+1])/2;
            svg.append("<rect x=\"").append(xy.format(left)).append("\" y=\"").append(top)
                    .append("\" width=\"").append(xy.format(right-left)).append("\" height=\"")
                    .append(HEIGHT).append("\" fill=\"#D7F1DF\"><title>Passed at p12 = ")
                    .append(p12[i]).append("</title></rect>\n");
        }
        // Normalize before subtracting so even opposite extreme finite values have a finite span.
        double scale = Math.max(-low, high), span = high/scale - low/scale;
        for (int k = 0; k <= 4; k++) {
            int y = top + 8 + (HEIGHT-16)*k/4;
            double tick = high*((4-k)/4.0) + low*(k/4.0);
            svg.append("<path d=\"M90 ").append(y).append(" h960\" stroke=\"#CAD8DE\"/>\n");
            text(svg, 79, y+5, "end", tick != 0 && (Math.abs(tick) < .001 || Math.abs(tick) >= 1000)
                    ? small.format(tick) : xy.format(tick));
        }
        svg.append("<path d=\"M").append(xy.format(marker)).append(' ').append(top).append(" v")
                .append(HEIGHT).append("\" stroke=\"#293E54\" stroke-dasharray=\"5 3\" stroke-width=\"2\"/>\n");
        for (int h = 0; h < 5; h++) {
            svg.append("<polyline fill=\"none\" ").append(style(h)).append(" points=\"");
            for (int i = 0; i < x.length; i++) {
                double y = top + 8 + (HEIGHT-16)*(high/scale - values[i][h]/scale)/span;
                svg.append(xy.format(x[i])).append(',').append(xy.format(y)).append(' ');
            }
            svg.append("\"/>\n");
        }
        // At dense grids one transparent hover target per p12 exposes all five values together.
        for (int i = 0; i < x.length; i++) {
            if (x.length <= 80) {
                for (int h = 0; h < 5; h++) {
                    double y = top + 8 + (HEIGHT-16)*(high/scale - values[i][h]/scale)/span;
                    svg.append("<circle cx=\"").append(xy.format(x[i])).append("\" cy=\"").append(xy.format(y))
                            .append("\" r=\"3.6\" fill=\"").append(COLOR[h]).append("\" stroke=\"white\"/>\n");
                }
            }
            double left = i == 0 ? 90 : (x[i-1] + x[i])/2;
            double right = i == x.length-1 ? 1050 : (x[i] + x[i+1])/2;
            svg.append("<rect x=\"").append(xy.format(left)).append("\" y=\"").append(top)
                    .append("\" width=\"").append(xy.format(right-left)).append("\" height=\"")
                    .append(HEIGHT).append("\" fill=\"transparent\"><title>").append(name).append(" at p12 = ")
                    .append(p12[i]).append(pass[i] ? " (pass)" : " (fail)");
            for (int h = 0; h < 5; h++) svg.append("\nH").append(h).append(" = ").append(values[i][h]);
            svg.append("</title></rect>\n");
        }
    }

    private static double logRatio(double a, double b) {
        return a - b < b ? Math.log1p((a-b)/b) : Math.log(a) - Math.log(b);
    }

    private static String style(int h) {
        return "stroke=\"" + COLOR[h] + "\" stroke-width=\"" + (h == 4 ? 3 : 2)
                + "\" stroke-dasharray=\"" + DASH[h] + "\"";
    }

    private static void text(StringBuilder svg, int x, int y, String anchor, String value) {
        int limit = value.chars().allMatch(ch -> ch < 128) ? 124 : 65;
        String visible = value.codePointCount(0, value.length()) <= limit ? value :
                value.substring(0, value.offsetByCodePoints(0, limit-1)) + "\u2026";
        svg.append("<text x=\"").append(x).append("\" y=\"").append(y).append("\" text-anchor=\"")
                .append(anchor).append("\">");
        if (!visible.equals(value)) svg.append("<title>").append(xml(value)).append("</title>");
        svg.append(xml(visible)).append("</text>\n");
    }

    private static String xml(String value) {
        var out = new StringBuilder();
        value.codePoints().forEach(cp -> {
            switch (cp) {
                case '&' -> out.append("&amp;");
                case '<' -> out.append("&lt;");
                case '>' -> out.append("&gt;");
                case '"' -> out.append("&quot;");
                case '\'' -> out.append("&apos;");
                default -> out.appendCodePoint(cp < 32 || cp >= 0xD800 && cp <= 0xDFFF ||
                        cp == 0xFFFE || cp == 0xFFFF ? 0xFFFD : cp);
            }
        });
        return out.toString();
    }
}
