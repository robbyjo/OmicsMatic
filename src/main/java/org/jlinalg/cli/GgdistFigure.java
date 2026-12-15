/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.geom.Point2D;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;

/** A standalone SVG of the computed slab and nested central intervals. */
final class GgdistFigure {
    record Panel(String group, GgdistStats.Result result) {}
    private record Layout(boolean horizontal, double start, double end, double baseline,
                          double extent, double low, double high) {
        Point2D point(double value, double thickness) {
            double fraction = Double.isFinite(high - low)
                ? (value - low) / (high - low) : (value / 2 - low / 2) / (high / 2 - low / 2);
            double position = start + fraction * (end - start);
            return horizontal ? new Point2D.Double(position, baseline - thickness * extent)
                : new Point2D.Double(baseline + thickness * extent, position);
        }
    }

    private GgdistFigure() {}

    static void write(Path file, String label, GgdistData.Transform tr, String orientation,
                      String side, List<Panel> panels) throws IOException {
        boolean horizontal = orientation.equals("horizontal");
        if (!horizontal && !orientation.equals("vertical")) throw new IllegalArgumentException("Unknown orientation: " + orientation);
        boolean twoSides = side.equals("both");
        if (!twoSides && !side.equals("top")) throw new IllegalArgumentException("Unknown slab side: " + side);
        if (panels.isEmpty()) throw new IllegalArgumentException("A figure requires at least one group");
        double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
        for (Panel panel : panels) {
            for (var interval : panel.result().intervals()) {
                low = Math.min(low, interval.lower());
                high = Math.max(high, interval.upper());
            }
            for (var slab : panel.result().slab()) {
                if (Double.isFinite(slab.x())) {
                    low = Math.min(low, slab.x());
                    high = Math.max(high, slab.x());
                }
            }
        }
        if (!Double.isFinite(low) || !Double.isFinite(high)) throw new IllegalArgumentException("No finite plotting coordinates");
        if (low == high) {
            double padding = Math.max(.25, Math.abs(low) * .02);
            if (Double.isFinite(low - padding)) low -= padding;
            if (Double.isFinite(high + padding)) high += padding;
        }

        int width = horizontal ? 820 : Math.max(500, 140 * panels.size() + 130);
        int height = horizontal ? 90 + 135 * panels.size() : 540;
        double left = horizontal ? 56 : 86;
        double start = horizontal ? left : height - 106, end = horizontal ? width - 40 : 30;
        double baseAxis = horizontal ? height - 60 : left;
        StringBuilder svg = new StringBuilder();
        svg.append("<svg xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" viewBox=\"0 0 ")
            .append(width).append(' ').append(height).append("\" font-family=\"system-ui,sans-serif\" fill=\"#222\">\n");
        svg.append("<title>").append(xml(label)).append("</title><desc>Distributions with a median dot and central intervals. Slab heights are normalized separately within each group.</desc>\n");
        svg.append("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n");
        for (int i = 0; i < panels.size(); i++) {
            Panel p = panels.get(i);
            double midpoint = horizontal ? 34 + 135 * i : left + (width - left - 28) * (i + .5) / panels.size();
            double baseline = horizontal ? midpoint + (twoSides ? 48 : 88) : midpoint - (twoSides ? 0 : 23);
            double extent = horizontal ? (twoSides ? 40 : 79) : (twoSides ? 41 : 62);
            var layout = new Layout(horizontal, start, end, baseline, extent, low, high);
            svg.append("<g class=\"group\"><title>").append(xml(p.group())).append("</title>\n");
            if (horizontal) text(svg, left, midpoint - 7, "start", p.group());
            else {
                svg.append("<g transform=\"translate(").append(num(midpoint)).append(' ').append(height - 87).append(") rotate(28)\">");
                text(svg, 0, 0, "start", p.group());
                svg.append("</g>\n");
            }
            drawPanel(svg, layout, p, twoSides, color(p.group(), i));
            svg.append("</g>\n");
        }
        Layout axis = new Layout(horizontal, start, end, baseAxis, 1, low, high);
        line(svg, axis.point(low, 0), axis.point(high, 0), "#353535", 1);
        for (double tick : ticks(low, high, tr.log())) {
            Point2D here = axis.point(tick, 0);
            double x = here.getX(), y = here.getY();
            var tickEnd = new Point2D.Double(x - (horizontal ? 0 : 5), y + (horizontal ? 5 : 0));
            line(svg, here, tickEnd, "#353535", 1);
            text(svg, x - (horizontal ? 0 : 9), y + (horizontal ? 21 : 4), horizontal ? "middle" : "end", value(tr.original(tick)));
        }
        if (horizontal) text(svg, (start + end) / 2, height - 10, "middle", label);
        else {
            svg.append("<g transform=\"translate(17 ").append(num((start + end) / 2)).append(") rotate(-90)\">");
            text(svg, 0, 0, "middle", label);
            svg.append("</g>\n");
        }
        svg.append("</svg>\n");
        Files.writeString(file, svg, StandardCharsets.UTF_8);
    }

    private static void drawPanel(StringBuilder svg, Layout layout, Panel panel, boolean twoSides, String color) {
        var slab = panel.result().slab();
        double peak = slab.stream().mapToDouble(GgdistStats.Slab::pdf).filter(Double::isFinite).max().orElse(0);
        if (peak > 0) {
            svg.append("<path class=\"slab\" fill=\"").append(color).append("\" fill-opacity=\"0.9\" d=\"");
            boolean started = false;
            for (var row : slab) {
                if (!Double.isFinite(row.pdf()) || !Double.isFinite(row.x())) continue;
                appendPoint(svg, started ? 'L' : 'M', layout.point(row.x(), row.pdf() / peak));
                started = true;
            }
            for (int i = slab.size() - 1; i >= 0; i--) {
                var row = slab.get(i);
                if (Double.isFinite(row.pdf()) && Double.isFinite(row.x())) {
                    appendPoint(svg, 'L', layout.point(row.x(), twoSides ? -row.pdf() / peak : 0));
                }
            }
            svg.append("Z\"/>\n");
        }
        // A degenerate KDE has infinite density at its support; rasterizing that
        // as an arbitrary finite PDF would misstate the result.
        for (var row : slab) {
            if (row.pdf() == Double.POSITIVE_INFINITY && Double.isFinite(row.x())) {
                line(svg, layout.point(row.x(), twoSides ? -1 : 0), layout.point(row.x(), 1), color, 2);
            }
        }
        var intervals = new ArrayList<>(panel.result().intervals());
        intervals.sort(Comparator.comparingDouble(GgdistStats.Interval::width).reversed());
        int levels = (int) intervals.stream().map(GgdistStats.Interval::width).distinct().count();
        int level = 0;
        double previous = -1;
        for (var interval : intervals) {
            if (previous >= 0 && previous != interval.width()) level++;
            double stroke = levels == 1 ? 4 : 2 + 5.0 * level / (levels - 1);
            line(svg, layout.point(interval.lower(), 0), layout.point(interval.upper(), 0), "#252525", stroke);
            previous = interval.width();
        }
        if (!intervals.isEmpty()) {
            var p = layout.point(intervals.get(0).point(), 0);
            svg.append("<circle class=\"median\" cx=\"").append(num(p.getX())).append("\" cy=\"")
                .append(num(p.getY())).append("\" r=\"4.6\" fill=\"#191919\"/>\n");
        }
    }

    private static List<Double> ticks(double low, double high, boolean log) {
        var values = new ArrayList<Double>();
        if (log && high - low >= 1.8) {
            int step = Math.max(1, (int) Math.ceil((high - low) / 6));
            for (double x = Math.ceil(low / step) * step; x <= high; x += step) values.add(x);
        }
        if (values.size() < 2) {
            values.clear();
            for (int i = 0; i <= 4; i++) values.add((1 - i / 4.0) * low + i / 4.0 * high);
        }
        return values;
    }

    static String color(String name, int index) {
        String lower = name.toLowerCase(Locale.ROOT);
        if (lower.contains("multiome")) return "#792374";
        if (lower.contains("atac")) return "#006479";
        return List.of("#416983", "#96642B", "#51735C", "#76578D").get(index % 4);
    }

    static String value(double v) {
        if (!Double.isFinite(v)) return Double.toString(v);
        BigDecimal d = BigDecimal.valueOf(v).round(new MathContext(5)).stripTrailingZeros();
        return (Math.abs(v) >= .001 && Math.abs(v) < 1e7 || v == 0) ? d.toPlainString() : d.toString();
    }

    private static String num(double v) { return Double.toString(Math.round(v * 100) / 100.0); }

    static String xml(String s) {
        StringBuilder clean = new StringBuilder();
        s.codePoints().filter(c -> c == 9 || c == 10 || c == 13 || (c >= 32 && c <= 0xD7FF)
                || (c >= 0xE000 && c <= 0xFFFD) || (c >= 0x10000 && c <= 0x10FFFF))
            .forEach(clean::appendCodePoint);
        return clean.toString().replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace("\"", "&quot;").replace("'", "&apos;");
    }

    static void text(StringBuilder svg, double x, double y, String anchor, String content) {
        svg.append("<text x=\"").append(num(x)).append("\" y=\"").append(num(y))
            .append("\" text-anchor=\"").append(anchor).append("\" font-size=\"12\">")
            .append(xml(content)).append("</text>\n");
    }

    private static void appendPoint(StringBuilder svg, char command, Point2D p) {
        svg.append(command).append(num(p.getX())).append(',').append(num(p.getY()));
    }

    private static void line(StringBuilder svg, Point2D a, Point2D b, String color, double stroke) {
        svg.append("<path d=\"");
        appendPoint(svg, 'M', a);
        appendPoint(svg, 'L', b);
        svg.append("\" stroke=\"").append(color).append("\" stroke-width=\"").append(num(stroke))
            .append("\" fill=\"none\"/>\n");
    }
}
