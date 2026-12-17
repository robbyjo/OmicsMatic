/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.jlinalg.cli.StainedGlassCli.Point;

/** StainedGlass 0.6 quantile classes and pre-device plot geometry. */
final class StainedGlassPlot {
    private StainedGlassPlot() {}

    // Spectral, reversed after selecting the occupied colors as in scales::brewer_pal.
    private static final String[] PALETTES = {
        "", "FC8D59", "FFFFBF FC8D59", "99D594 FFFFBF FC8D59",
        "2B83BA ABDDA4 FDAE61 D7191C",
        "2B83BA ABDDA4 FFFFBF FDAE61 D7191C",
        "3288BD 99D594 E6F598 FEE08B FC8D59 D53E4F",
        "3288BD 99D594 E6F598 FFFFBF FEE08B FC8D59 D53E4F",
        "3288BD 66C2A5 ABDDA4 E6F598 FEE08B FDAE61 F46D43 D53E4F",
        "3288BD 66C2A5 ABDDA4 E6F598 FFFFBF FEE08B FDAE61 F46D43 D53E4F",
        "5E4FA2 3288BD 66C2A5 ABDDA4 E6F598 FEE08B FDAE61 F46D43 D53E4F 9E0142",
        "5E4FA2 3288BD 66C2A5 ABDDA4 E6F598 FFFFBF FEE08B FDAE61 F46D43 D53E4F 9E0142"
    };

    // R quantile type 7 with seq(0, 1, by = 1/11) and unique breaks.
    private static double[] limits(double[] x) {
        Arrays.sort(x);
        double[] breaks = new double[12];
        int used = 0;
        for (int j = 0; j <= 11; j++) {
            double rank = 1 + (x.length - 1) * (j * (1.0 / 11));
            int lo = (int) rank - 1;
            double h = rank - (lo + 1);
            double q = x[lo];
            if (h > 0 && x[lo + 1] != q) q = (1 - h) * q + h * x[lo + 1];
            if (used == 0 || q != breaks[used - 1]) breaks[used++] = q;
        }
        return Arrays.copyOf(breaks, used);
    }

    private static int category(double[] limits, double x) {
        int index = 1;
        while (index + 1 < limits.length && x > limits[index]) index++;
        return index;
    }

    // apply(data.frame, 1, diamond) converts the mixed frame to character
    // columns. R chooses one display precision per column with digits = 7.
    private static final class Display {
        private int decimals, significant = 1, left = 1;
        private boolean negative, threeDigits;
        private static final java.math.MathContext SEVEN =
                new java.math.MathContext(7, java.math.RoundingMode.HALF_EVEN);

        void observe(double x) {
            if (x == 0) return;
            negative |= x < 0;
            var rounded = new java.math.BigDecimal(Math.abs(x), SEVEN).stripTrailingZeros();
            int before = rounded.precision() - rounded.scale();
            left = Math.max(left, before + (x < 0 ? 1 : 0));
            decimals = Math.max(decimals, rounded.scale());
            significant = Math.max(significant, rounded.precision());
            threeDigits |= Math.abs(before - 1) > 99;
        }

        double convert(double x) {
            if (x == 0) return x;
            int fixed = left + decimals + (decimals > 0 ? 1 : 0);
            int scientific = significant + (significant > 1 ? 1 : 0) +
                    (negative ? 1 : 0) + (threeDigits ? 5 : 4);
            if (fixed <= scientific) {
                if (x == Math.rint(x)) return x;
                return new java.math.BigDecimal(x).setScale(decimals, java.math.RoundingMode.HALF_EVEN).doubleValue();
            }
            return new java.math.BigDecimal(x, new java.math.MathContext(significant,
                    java.math.RoundingMode.HALF_EVEN)).doubleValue();
        }
    }

    private record Panel(String name, List<Point> points, int width, int end, double scale,
                         double[] limits, int[] counts, String[] colors, Display w, Display z, double offset) {
        static Panel of(String name, List<Point> data, int window, double[] global) {
            double[] breaks = global == null
                    ? StainedGlassPlot.limits(data.stream().mapToDouble(Point::identity).toArray()) : global;
            int[] counts = new int[Math.max(2, breaks.length)];
            int width = 0, end = 0, right = 0;
            double wMax = 0;
            Display w = new Display(), z = new Display();
            for (Point p : data) {
                counts[category(breaks, p.identity())]++;
                width = Math.max(width, p.width());
                end = Math.max(end, Math.max(p.xEnd(), p.yEnd()));
                right = Math.max(right, p.x());
                double a = (double) p.x() / window, b = (double) p.y() / window;
                wMax = Math.max(wMax, a + b);
                w.observe(a + b);
                z.observe(b - a);
            }
            String[] colors = new String[counts.length];
            int occupied = (int) Arrays.stream(counts).filter(c -> c > 0).count();
            String[] palette = PALETTES[occupied].split(" ");
            int index = 0;
            for (int i = 1; i < counts.length; i++)
                if (counts[i] > 0) colors[i] = "#" + palette[index++];
            double scale = right == 0 ? 0 : right / wMax;
            double side = scale == 0 ? 0 : width / scale;
            Display d = new Display();
            d.observe(side);
            return new Panel(name, data, width, end, scale, breaks, counts, colors, w, z,
                    Math.sqrt(2) / 2 * d.convert(side));
        }
    }

    static void draw(Map<String, List<Point>> data, boolean shared, Path dir, List<String> warnings) throws IOException {
        int window = data.values().stream().flatMap(List::stream).mapToInt(Point::width).max().orElseThrow();
        double[] global = shared
                ? limits(data.values().stream().flatMap(List::stream).mapToDouble(Point::identity).toArray()) : null;
        var panels = data.entrySet().stream()
                .map(e -> Panel.of(e.getKey(), e.getValue(), window, global)).toList();
        int triangles = (int) panels.stream().filter(p -> p.scale > 0).count();
        try (var tiles = Files.newBufferedWriter(dir.resolve("tiles.tsv"));
             var bins = Files.newBufferedWriter(dir.resolve("bins.tsv"));
             var vertices = Files.newBufferedWriter(dir.resolve("vertices.tsv"));
             var square = Files.newBufferedWriter(dir.resolve("square.svg"));
             var triangle = triangles == 0 ? null : Files.newBufferedWriter(dir.resolve("triangle.svg"))) {
            tiles.write("panel\trow\tidentity\tbin\tfill\tx\ty\twidth\n");
            bins.write("panel\tbin\tlower\tupper\tcount\tfill\n");
            vertices.write("panel\trow\tvertex\tx\ty\tfill\n");
            begin(square, panels.size(), false);
            if (triangle != null) begin(triangle, triangles, true);
            int s = 0, t = 0;
            for (Panel panel : panels) {
                if (Arrays.stream(panel.counts).filter(c -> c > 0).count() == 1)
                    warnings.add("WARNING. " + panel.name + " has one identity class. Check the input percentages.");
                for (int i = 1; i < panel.counts.length; i++) {
                    bins.write(panel.name + "\t" + i + "\t" + panel.limits[i - 1] + "\t" +
                            panel.limits[Math.min(i, panel.limits.length - 1)] + "\t" + panel.counts[i] +
                            "\t" + Objects.toString(panel.colors[i], "NA") + "\n");
                }
                startPanel(square, panel, s++, false, shared, window);
                if (panel.scale > 0) startPanel(triangle, panel, t++, true, shared, window);
                else warnings.add("WARNING. " + panel.name + " has no positive query start. " +
                        "Triangle omitted because its scale is undefined. Inspect tiles.tsv.");
                int row = 0, removed = 0;
                for (Point point : panel.points) {
                    int bin = category(panel.limits, point.identity());
                    String fill = panel.colors[bin];
                    tiles.write(panel.name + "\t" + (++row) + "\t" + point.identity() + "\t" + bin +
                            "\t" + fill + "\t" + point.x() + "\t" + point.y() + "\t" + panel.width + "\n");
                    if (!drawTile(square, point, panel, fill)) removed++;
                    if (panel.scale > 0) drawDiamond(triangle, vertices, point, panel, window, row, fill);
                }
                if (removed > 0) warnings.add("WARNING. " + panel.name + " omits " + removed +
                        " boundary tiles outside the square axes. Inspect tiles.tsv for all rows.");
                square.write("</g></g>\n");
                if (panel.scale > 0) triangle.write("</g></g>\n");
            }
            square.write("</svg>\n");
            if (triangle != null) triangle.write("</svg>\n");
        }
    }

    private static void begin(Writer out, int panels, boolean triangle) throws IOException {
        out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1100 " +
                (long) panels * (triangle ? 550 : 750) + "\">\n");
        out.write("<title>StainedGlass identity " + (triangle ? "triangles" : "squares") + "</title>\n"
                + "<style>text{font:15px Arial,sans-serif;fill:#26364b;font-variant-numeric:tabular-nums}"
                + ".name{font-size:24px;font-weight:bold}.small{font-size:13px;fill:#4c6179}</style>\n"
                + "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
    }

    private static String label(double x) {
        return java.math.BigDecimal.valueOf(x).round(new java.math.MathContext(6))
                .stripTrailingZeros().toPlainString();
    }

    private static void startPanel(Writer out, Panel p, int index, boolean tri, boolean shared, int window)
            throws IOException {
        double height = tri ? 355 : 590;
        double xMax = p.end, yMax = p.end;
        if (tri) {
            double half = p.offset;
            for (Point point : p.points) {
                double a = (double) point.x() / window, b = (double) point.y() / window;
                xMax = Math.max(xMax, (p.w.convert(a + b) + half) * p.scale);
                yMax = Math.max(yMax, (p.z.convert(b - a) + half) * p.width);
            }
        }
        out.write("<g transform=\"translate(0 " + (long) index * (tri ? 550 : 750) + ")\">\n");
        out.write("<text class=\"name\" x=\"90\" y=\"42\" font-size=\"16\">" + p.name + "</text>\n");
        out.write("<text x=\"90\" y=\"71\">" + p.points.size() + " comparisons &#183; " + p.width +
                " bp window &#183; " + (shared ? "shared" : "panel") + " quantiles</text>\n");
        out.write("<text x=\"740\" y=\"101\">Identity (%)</text>"
                + "<text x=\"1030\" y=\"101\" text-anchor=\"end\">Rows</text>\n");
        int pos = 0;
        for (int i = 1; i < p.colors.length; i++) {
            if (p.colors[i] == null) continue;
            int y = 135 + 30 * pos++;
            String range = p.limits.length == 1 ? label(p.limits[0]) :
                    (i == 1 ? "[" : "(") + label(p.limits[i - 1]) + ", " + label(p.limits[i]) + "]";
            out.write("<rect x=\"740\" y=\"" + (y - 14) + "\" width=\"24\" height=\"16\" fill=\"" +
                    p.colors[i] + "\"/><text x=\"778\" y=\"" + y + "\">" + range + "</text>"
                    + "<text text-anchor=\"end\" x=\"1030\" y=\"" + y + "\">" + p.counts[i] + "</text>\n");
        }
        double base = 97 + height;
        out.write("<rect x=\"90\" y=\"97\" width=\"590\" height=\"" + height + "\" fill=\"#f6f8fa\" stroke=\"#bbc8d1\"/>\n");
        for (int i = 0; i <= 4; i++) {
            out.write("<text class=\"small\" x=\"" + (90 + 590 * i / 4.0) + "\" y=\"" + (base + 22) +
                    "\" text-anchor=\"middle\">" + label(i * xMax / 4e6) + "</text>\n");
            if (!tri) out.write("<text class=\"small\" x=\"80\" y=\"" + (base - height * i / 4 + 5) +
                    "\" text-anchor=\"end\">" + label(i * yMax / 4e6) + "</text>\n");
        }
        out.write("<text x=\"385\" y=\"" + (base + 47) + "\" text-anchor=\"middle\">Position (Mbp)</text>\n");
        out.write("<g transform=\"translate(90 " + base + ") scale(" + 590 / xMax + " " + (-height / yMax) + ")\">\n");
    }

    private static boolean drawTile(Writer out, Point p, Panel panel, String fill) throws IOException {
        double x = p.x() - panel.width / 2.0, y = p.y() - panel.width / 2.0;
        if (x < 0 || y < 0 || x + panel.width > panel.end || y + panel.width > panel.end) return false;
        out.write("<rect x=\"" + x + "\" y=\"" + y + "\" width=\"" + panel.width +
                "\" height=\"" + panel.width + "\" fill=\"" + fill + "\"><title>" +
                p.identity() + "%</title></rect>\n");
        return true;
    }

    private static void drawDiamond(Writer svg, Writer table, Point p, Panel panel, int window, int row,
                                    String fill) throws IOException {
        double a = (double) p.x() / window, b = (double) p.y() / window;
        double offset = panel.offset, w = panel.w.convert(a + b), z = panel.z.convert(b - a);
        StringBuilder points = new StringBuilder();
        int visible = 0;
        for (int k = 0; k < 4; k++) {
            double x = (w + (k == 0 ? offset : k == 2 ? -offset : 0)) * panel.scale;
            double y = (z + (k == 1 ? offset : k == 3 ? -offset : 0)) * panel.width;
            table.write(panel.name + "\t" + row + "\t" + (k + 1) + "\t" + x + "\t" + y + "\t" + fill + "\n");
            if (x < 0 || y < 0) continue;
            points.append(x).append(',').append(y).append(' ');
            visible++;
        }
        if (visible >= 3) svg.write("<polygon fill=\"" + fill + "\" points=\"" + points +
                "\"><title>" + p.identity() + "%</title></polygon>\n");
    }

    // ColorBrewer notice follows.
    static final String NOTICE = """
            This product includes color specifications and designs developed by Cynthia Brewer (http://colorbrewer.org/).

            Apache-Style Software License for ColorBrewer software
            and ColorBrewer Color Schemes
            Version 1.1


            Copyright (c) 2002 Cynthia Brewer, Mark Harrower, and The
            Pennsylvania State University. All rights reserved.

            Redistribution and use in source and binary forms, with or without
            modification, are permitted provided that the following conditions are met:

            1. Redistributions as source code must retain the above copyright notice,
            this list of conditions and the following disclaimer.
            2. The end-user documentation included with the redistribution, if any, must
            include the following acknowledgment: This product includes color
            specifications and designs developed by Cynthia Brewer
            (http://colorbrewer.org/). Alternately, this acknowledgment may appear in
            the software itself, if and wherever such third-party acknowledgments
            normally appear.
            3. The name "ColorBrewer" must not be used to endorse or promote products
            derived from this software without prior written permission. For written
            permission, please contact Cynthia Brewer at cbrewer@psu.edu.
            4. Products derived from this software may not be called "ColorBrewer", nor
            may "ColorBrewer" appear in their name, without prior written permission of
            the Cynthia Brewer.

            THIS SOFTWARE IS PROVIDED "AS IS" AND ANY EXPRESSED OR IMPLIED WARRANTIES,
            INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
            FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL CYNTHIA
            BREWER, MARK HARROWER, OR THE PENNSYLVANIA STATE UNIVERSITY BE LIABLE FOR
            ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
            DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
            SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
            CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
            LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
            OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
            DAMAGE.


            Where applicable the same conditions apply to the R code wrapper
            implementing the ColorBrewer color schemes.
            """;
}
