/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;

import static java.math.BigDecimal.valueOf;

/** Horizontal coefficient intervals. Coordinates and limits are already on their display scale. */
final class JtoolsPlot {
    record Point(String label, String term, double estimate, double lower, double upper) {}

    private static final int TOP = 110, LEFT = 356, RIGHT = 916;
    private static final String INK = "#162f43", MUTED = "#465f73";
    private static final String[] COLORS = {"#006c76", "#a64a12", "#534d99", "#853f65"};
    private static final String[] SYMBOLS = {"<circle r=\"5.7\"/>", "<path d=\"M0 -7L7 0 0 7 -7 0Z\"/>",
            "<rect x=\"-5\" y=\"-5\" width=\"10\" height=\"10\"/>", "<path d=\"M0 -7L7 5H-7Z\"/>"};
    private final StringBuilder svg = new StringBuilder();
    private final BigDecimal low, span;
    private final int reference;
    private final String interval;

    static void write(Path file, String title, List<Point> points, double level, boolean exp) throws IOException {
        new JtoolsPlot(points, level, exp).draw(file, title, points);
    }

    private JtoolsPlot(List<Point> points, double level, boolean exp) throws IOException {
        if (points.isEmpty() || !(level > 0 && level < 1))
            throw new IOException("Plotting requires coefficients and a confidence level between 0 and 1");
        reference = exp ? 1 : 0;
        interval = valueOf(level).movePointRight(2).stripTrailingZeros().toPlainString() + "% confidence interval";
        double min = reference, max = reference;
        for (Point p : points) {
            if (!Double.isFinite(p.estimate) || !Double.isFinite(p.lower) || !Double.isFinite(p.upper)
                    || p.lower > p.upper) throw new IOException("Check the estimate and interval for " + p.term);
            min = Math.min(min, Math.min(p.lower, p.estimate));
            max = Math.max(max, Math.max(p.upper, p.estimate));
        }
        // Decimal subtraction keeps finite endpoints usable even if max - min overflows a double.
        low = valueOf(min == max ? reference - 1 : min);
        span = valueOf(min == max ? reference + 1 : max).subtract(low);
    }

    private double x(BigDecimal value) {
        double f = value.subtract(low).divide(span, MathContext.DECIMAL64).doubleValue();
        return LEFT + Math.rint(f * (RIGHT - LEFT) * 1000) / 1000;
    }

    private void draw(Path file, String title, List<Point> points) throws IOException {
        var rows = new LinkedHashMap<String, List<Point>>();
        for (Point p : points) rows.computeIfAbsent(p.label, k -> new ArrayList<>()).add(p);
        int bottom = TOP + rows.values().stream().mapToInt(JtoolsPlot::height).sum();
        svg.append("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1360\" height=\"").append(bottom + 94)
                .append("\" viewBox=\"0 0 1360 ").append(bottom + 94).append("\" role=\"img\" aria-labelledby=\"title desc\">\n")
                .append("<title id=\"title\">").append(xml(title)).append("</title>\n")
                .append("<desc id=\"desc\">Markers show estimates. Whiskers show the ").append(interval)
                .append(". The dashed line marks ").append(reference).append(".</desc>\n")
                .append("<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
                .append("<g font-family=\"sans-serif\" style=\"font-variant-numeric:tabular-nums\">\n");
        text(32, 49, title, 27, "start", INK, true, 80);
        text(32, 93, "Term", 15, "start", MUTED, true, 20);
        text(1064, 93, "Estimate", 15, "end", MUTED, true, 20);
        text(1209, 93, interval, 15, "middle", MUTED, true, 29);
        svg.append("<path d=\"M356 88h32\" stroke=\"#43576c\" stroke-width=\"2\" stroke-dasharray=\"6 4\"/>\n");
        text(398, 93, "Reference " + reference, 15, "start", MUTED, false, 20);
        int top = TOP, index = 0;
        for (var row : rows.values()) {
            if (index++ % 2 == 0) svg.append("<rect x=\"20\" y=\"").append(top)
                    .append("\" width=\"1320\" height=\"").append(height(row)).append("\" fill=\"#f1f6f8\"/>\n");
            top += height(row);
        }
        axis(bottom);
        top = TOP;
        for (var row : rows.values()) {
            int center = top + height(row) / 2;
            text(32, center + 5, row.get(0).label, 15, "start", INK, true, row.size() == 1 ? 29 : 17);
            for (int i = 0; i < row.size(); i++)
                point(row.get(i), center + 15 * (2 * i + 1 - row.size()), i, row.size() > 1);
            top += height(row);
        }
        Files.writeString(file, svg.append("</g>\n</svg>\n"));
    }

    private static int height(List<Point> row) {
        return 22 + row.size() * 30;
    }

    private void axis(int bottom) {
        // Aim for five to six intervals. Draw the null separately, even for a range far from it.
        BigDecimal raw = span.divide(valueOf(6), MathContext.DECIMAL64);
        BigDecimal unit = BigDecimal.ONE.scaleByPowerOfTen(raw.precision() - raw.scale() - 1);
        double ratio = raw.divide(unit).doubleValue();
        BigDecimal step = unit.multiply(valueOf(ratio <= 1 ? 1 : ratio <= 2 ? 2 : ratio <= 2.5 ? 2.5 : ratio <= 5 ? 5 : 10));
        BigDecimal first = low.divide(step, 0, RoundingMode.CEILING).multiply(step);
        double ref = x(valueOf(reference));
        for (BigDecimal tick = first; tick.compareTo(low.add(span)) <= 0; tick = tick.add(step)) {
            double at = x(tick);
            if (Math.abs(at - ref) < 79) continue;
            svg.append("<path d=\"M").append(at).append(' ').append(TOP).append('V').append(bottom + 5)
                    .append("\" stroke=\"#ccd9df\"/>\n");
            String label = decimal(tick);
            if (reference == 1 && label.length() > 11) label = offset(tick);
            text(at, bottom + 26, label, 13, "middle", MUTED, false, 14);
        }
        svg.append("<path id=\"reference\" d=\"M").append(ref).append(' ').append(TOP).append('V').append(bottom)
                .append("\" stroke=\"#43576c\" stroke-width=\"2\" stroke-dasharray=\"6 4\"/>\n")
                .append("<path d=\"M320 ").append(bottom).append("H952\" stroke=\"#738699\"/>\n");
        text(ref, bottom + 26, Integer.toString(reference), 14, "middle", INK, true, 10);
        text((LEFT + RIGHT) / 2, bottom + 64, reference == 1 ? "Exponentiated coefficient" : "Coefficient",
                17, "middle", INK, true, 40);
    }

    private void point(Point p, int y, int index, boolean repeated) {
        double left = x(valueOf(p.lower)), right = x(valueOf(p.upper)), center = x(valueOf(p.estimate));
        String color = COLORS[index % COLORS.length];
        String tooltip = xml(p.label + " · " + p.term + " · Estimate " + p.estimate + " · " + interval
                + " [" + p.lower + ", " + p.upper + "]");
        svg.append("<g data-term=\"").append(xml(p.term)).append("\" role=\"img\" tabindex=\"0\" aria-label=\"")
                .append(tooltip).append("\"><title>").append(tooltip).append("</title>\n");
        if (repeated) text(302, y + 5, p.term, 13, "end", color, false, 13);
        svg.append("<path d=\"M").append(left).append(' ').append(y).append('H').append(right)
                .append('M').append(left).append(' ').append(y - 5).append("v10M").append(right).append(' ')
                .append(y - 5).append("v10\" stroke=\"").append(color).append("\" stroke-width=\"2.3\"/>\n")
                .append("<g transform=\"translate(").append(center).append(' ').append(y)
                .append(")\" fill=\"").append(color).append("\" stroke=\"white\" stroke-width=\"1.4\">")
                .append(SYMBOLS[index % SYMBOLS.length]).append("</g>\n");
        text(1064, y + 5, number(p.estimate), 15, "end", INK, true, 12);
        text(1209, y + 5, "[" + number(p.lower) + ", " + number(p.upper) + "]", 14, "middle", MUTED, false, 28);
        svg.append("</g>\n");
    }

    private String number(double value) {
        BigDecimal rounded = valueOf(value).round(new MathContext(4));
        return reference == 1 && value != 1 && rounded.compareTo(BigDecimal.ONE) == 0
                ? offset(valueOf(value)) : decimal(rounded);
    }

    private static String offset(BigDecimal value) {
        BigDecimal delta = value.subtract(BigDecimal.ONE).round(new MathContext(4));
        return "1" + (delta.signum() > 0 ? "+" : "") + decimal(delta);
    }

    private static String decimal(BigDecimal value) {
        value = value.stripTrailingZeros();
        int exponent = value.precision() - value.scale() - 1;
        return exponent >= -3 && exponent <= 4 ? value.toPlainString()
                : value.scaleByPowerOfTen(-exponent).toPlainString() + "e" + exponent;
    }

    private void text(double x, int y, String s, int size, String anchor, String color, boolean bold, int max) {
        boolean clipped = s.codePointCount(0, s.length()) > max;
        int suffix = max / 3;
        String visible = clipped ? s.substring(0, s.offsetByCodePoints(0, max - 1 - suffix)) + "…"
                + s.substring(s.offsetByCodePoints(s.length(), -suffix)) : s;
        svg.append("<text x=\"").append(x).append("\" y=\"").append(y).append("\" text-anchor=\"").append(anchor)
                .append("\" font-size=\"").append(size).append("\" font-weight=\"").append(bold ? 700 : 400)
                .append("\" fill=\"").append(color).append('"');
        // Constrain wide glyphs in long labels while preserving the full text in a tooltip.
        if (visible.codePoints().map(c -> c >= 0x2e80 ? 10 : Character.isUpperCase(c) ? 8 : 6).sum() > max * 6)
            svg.append(" textLength=\"").append(max * size * .6).append("\" lengthAdjust=\"spacingAndGlyphs\"");
        svg.append('>');
        if (clipped) svg.append("<title>").append(xml(s)).append("</title>");
        svg.append(xml(visible)).append("</text>\n");
    }

    private static String xml(String value) {
        return value.replaceAll("[^\\x09\\x0A\\x0D\\x20-\\x{D7FF}\\x{E000}-\\x{FFFD}\\x{10000}-\\x{10FFFF}]", "\ufffd")
                .replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;");
    }
}
