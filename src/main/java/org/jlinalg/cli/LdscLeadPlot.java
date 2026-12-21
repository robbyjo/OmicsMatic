/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.List;
import java.util.Locale;
import java.util.TreeMap;
import org.jlinalg.cli.LdscLeads.Band;
import org.jlinalg.cli.LdscLeads.Point;

/** An offline, searchable trait plot. Statistical limits come from the same fit as the tables. */
final class LdscLeadPlot {
    private static final String[] COLORS = {
        "#006DA8", "#AC3C1B", "#00816C", "#6E4298", "#A96800", "#BE3773",
        "#4F7917", "#4755AB", "#006558", "#C25200", "#8D427C", "#168AA7",
        "#783625", "#837000", "#A62539", "#476574", "#7457CA", "#397B41"
    };
    private static final int LEFT = 144, RIGHT = 1130, TOP = 152, BASE = 672;
    private final DecimalFormat pixels = format("0.###");
    private final double xMin, xMax, yMin, yMax, xStep, yStep;

    private LdscLeadPlot(List<Point> points, String bars, List<Band> curve) throws IOException {
        if (points.isEmpty() || curve.size() < 2)
            throw new IOException("Supply traits and a fitted line with at least two coordinates");
        double x0 = Double.POSITIVE_INFINITY, x1 = Double.NEGATIVE_INFINITY;
        double y0 = Double.POSITIVE_INFINITY, y1 = Double.NEGATIVE_INFINITY;
        for (Point p : points) {
            x0 = Math.min(x0, p.leads());
            x1 = Math.max(x1, p.leads());
            y0 = Math.min(y0, p.lower(bars));
            y1 = Math.max(y1, p.upper(bars));
        }
        for (Band b : curve) {
            x0 = Math.min(x0, b.leads());
            x1 = Math.max(x1, b.leads());
            y0 = Math.min(y0, Math.min(b.fit(), b.lower()));
            y1 = Math.max(y1, Math.max(b.fit(), b.upper()));
        }
        if (y0 == y1) {
            double margin = Math.max(0.01, Math.abs(y0) * 0.05);
            y0 -= margin;
            y1 += margin;
        }
        xStep = Math.max(1, Math.ceil(step((x1 - x0) / 8)));
        yStep = step((y1 - y0) / 7);
        xMin = Math.max(0, x0 - 0.35 * xStep);
        xMax = x1 + 0.35 * xStep;
        yMin = y0 - 0.45 * yStep;
        yMax = y1 + 0.45 * yStep;
        if (!Double.isFinite(xMax - xMin) || !(xMax > xMin)
                || !Double.isFinite(yMax - yMin) || !(yMax > yMin) || !(yStep > 0))
            throw new IOException("Check nonfinite or unrepresentable plot limits");
    }

    static void write(Path file, String study, String bars, List<Point> points,
                      List<Band> curve, double r2) throws IOException {
        new LdscLeadPlot(points, bars, curve).render(file, study, bars, points, curve, r2);
    }

    private static DecimalFormat format(String pattern) {
        return new DecimalFormat(pattern, DecimalFormatSymbols.getInstance(Locale.ROOT));
    }

    private static double step(double target) {
        double unit = Math.pow(10, Math.floor(Math.log10(target)));
        double m = target / unit;
        return (m <= 1 ? 1 : m <= 2 ? 2 : m <= 2.5 ? 2.5 : m <= 5 ? 5 : 10) * unit;
    }

    private String x(double value) {
        return pixels.format(LEFT + (value - xMin) / (xMax - xMin) * (RIGHT - LEFT));
    }

    private String y(double value) {
        return pixels.format(BASE - (value - yMin) / (yMax - yMin) * (BASE - TOP));
    }

    private static String xml(String s) {
        return s.replaceAll("[^\\x09\\x0a\\x0d\\x20-\\x{d7ff}\\x{e000}-\\x{fffd}\\x{10000}-\\x{10ffff}]", "\uFFFD")
                .replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;")
                .replace("\t", "&#9;").replace("\n", "&#10;").replace("\r", "&#13;");
    }

    // Retain the complete text for assistive technology and hover. Count wide glyphs conservatively.
    private static String label(String value, int units) {
        int i = 0;
        while (i < value.length()) {
            int c = value.codePointAt(i);
            units -= c >= 128 || "MW@%".indexOf(c) >= 0 ? 2 : 1;
            if (units < 0) break;
            i += Character.charCount(c);
        }
        return i == value.length() ? xml(value) : xml(value.substring(0, i)) + "…";
    }

    private void render(Path file, String study, String bars, List<Point> points,
                        List<Band> curve, double r2) throws IOException {
        String interval = switch (bars) {
            case "se" -> "±1 SE";
            case "ci95" -> "normal 95% confidence interval";
            default -> throw new IOException("Choose se or ci95 for the plot");
        };
        var colors = new TreeMap<String,String>();
        for (Point p : points) colors.put(p.group(), "");
        int index = 0;
        for (var entry : colors.entrySet()) {
            int i = index++;
            entry.setValue(i < COLORS.length ? COLORS[i] : "hsl(" + (i * 137 % 360) + ",65%,33%)");
        }
        int rows = (colors.size() + 2) / 3;
        int footer = 824 + 30 * rows, height = footer + 65;
        var svg = new StringBuilder();
        svg.append("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\"").append(height)
            .append("\" viewBox=\"0 0 1200 ").append(height).append("\"")
            .append("""
                 role="img" aria-labelledby="title desc" font-family="Arial, sans-serif" font-size="16" fill="#19374B">
                <title id="title">Heritability and independent lead variants ·\s""").append(xml(study))
            .append("</title>\n<desc id=\"desc\">Each point represents a trait. Vertical bars show ")
            .append(interval).append(". The shaded area is the 95% confidence band for the fitted mean.")
            .append(" Traits may be correlated. Focus a marker for its values.</desc>\n")
            .append("""
                <style>circle:focus,circle:hover{stroke:#101828;stroke-width:3;outline:none}</style>
                <rect width="100%" height="100%" fill="#FFFFFF"/>
                <path d="M48 38H84" stroke="#007D75" stroke-width="5"/>
                <text x="96" y="43" font-size="15" font-weight="bold" fill="#00675E">LD SCORE REGRESSION</text>
                <text x="48" y="86" font-weight="bold" font-size="31">Heritability and independent lead variants</text>
                <text x="1152" y="43" text-anchor="end" font-weight="bold"><title>""")
            .append(xml(study)).append("</title>").append(label(study, 50)).append("</text>\n")
            .append("<text x=\"1152\" y=\"85\" text-anchor=\"end\" font-size=\"21\"><title>R² = ")
            .append(r2).append("</title>").append(points.size()).append(" traits · R² = ")
            .append(Double.isFinite(r2) ? format("0.0000").format(r2) : "unavailable").append("</text>\n")
            .append("""
                <rect x="49" y="108" width="38" height="15" fill="#B4D1DF"/>
                <path d="M49 115.5h38" stroke="#183D55" stroke-width="3"/>
                <text x="99" y="121">OLS fit with 95% confidence band for the mean</text>
                <path d="M557 106h8m-4 0v18m-4 0h8" stroke="#48697B" fill="none" stroke-width="1.5"/>
                <text x="576" y="121">Trait error bars ·\s""").append(interval).append("</text>\n");
        axes(svg);
        svg.append("<polygon fill=\"#B4D1DF\" fill-opacity=\"0.8\" points=\"");
        for (Band b : curve) svg.append(x(b.leads())).append(',').append(y(b.upper())).append(' ');
        for (int i = curve.size() - 1; i >= 0; --i) {
            Band b = curve.get(i);
            svg.append(x(b.leads())).append(',').append(y(b.lower())).append(' ');
        }
        svg.append("\"/>\n<g stroke-width=\"1.25\" stroke-opacity=\"0.60\" fill=\"none\">\n");
        for (Point p : points) {
            String px = x(p.leads()), hi = y(p.upper(bars)), lo = y(p.lower(bars));
            svg.append("<path stroke=\"").append(colors.get(p.group())).append("\" d=\"M")
                .append(px).append(' ').append(hi).append("V").append(lo)
                .append("m-2 0h4M").append(px).append(' ').append(hi).append("m-2 0h4\"/>\n");
        }
        svg.append("</g>\n<polyline fill=\"none\" stroke=\"#183D55\" stroke-width=\"3\" points=\"");
        for (Band b : curve) svg.append(x(b.leads())).append(',').append(y(b.fit())).append(' ');
        svg.append("\"/>\n<g stroke=\"white\" stroke-width=\"0.9\">\n");
        for (Point p : points) {
            String trait = xml(p.trait()), group = xml(p.group());
            String detail = trait + " · " + group + " · " + p.leads() + " leads · h² = " + p.h2()
                    + " · SE = " + p.se() + " · " + interval + " [" + p.lower(bars) + ", " + p.upper(bars) + "]";
            svg.append("<circle data-trait=\"").append(trait).append("\" data-group=\"").append(group)
                .append("\" cx=\"").append(x(p.leads())).append("\" cy=\"").append(y(p.h2()))
                .append("\" r=\"4.4\" fill=\"").append(colors.get(p.group()))
                .append("\" tabindex=\"0\" aria-label=\"").append(detail).append("\"><title>")
                .append(detail).append("</title></circle>\n");
        }
        svg.append("</g>\n<text x=\"48\" y=\"776\" font-weight=\"bold\">Trait groups</text>\n");
        index = 0;
        for (var entry : colors.entrySet()) {
            int px = 48 + 372 * (index / rows), py = 806 + 30 * (index % rows);
            svg.append("<g transform=\"translate(").append(px).append(' ').append(py).append(")\"><title>")
                .append(xml(entry.getKey())).append("</title><rect y=\"-12\" width=\"16\" height=\"13\" rx=\"3\" fill=\"")
                .append(entry.getValue()).append("\"/><text x=\"26\" font-size=\"14\">")
                .append(label(entry.getKey(), 44)).append("</text></g>\n");
            index++;
        }
        svg.append("<path d=\"M48 ").append(footer - 12).append("H1152\" stroke=\"#CEDDE4\"/>\n")
            .append("<text x=\"48\" y=\"").append(footer + 19).append("\" fill=\"#405F71\">")
            .append("Traits may be correlated. The ordinary least squares (OLS) band assumes independent residuals.</text>\n</svg>\n");
        Files.writeString(file, svg);
    }

    private void axes(StringBuilder svg) {
        var xTick = format("0");
        var yTick = format(yStep < 0.0001 || yStep >= 10000 ? "0.####E0" : "0.######");
        for (int i = 0; i < 20; i++) {
            double value = (Math.ceil(xMin / xStep) + i) * xStep;
            if (value > xMax) break;
            String px = x(value);
            svg.append("<path d=\"M").append(px).append(" 152V672\" stroke=\"#E0E9ED\"/>\n")
                .append("<text x=\"").append(px).append("\" y=\"700\" text-anchor=\"middle\">")
                .append(xTick.format(value)).append("</text>\n");
        }
        for (int i = 0; i < 20; i++) {
            double value = (Math.ceil(yMin / yStep) + i) * yStep;
            if (value > yMax) break;
            String py = y(value);
            svg.append("<path d=\"M144 ").append(py).append("H1130\" stroke=\"")
                .append(value == 0 ? "#91AAB7" : "#E0E9ED").append("\"/>\n")
                .append("<text x=\"130\" y=\"").append(py).append("\" dy=\"5\" text-anchor=\"end\">")
                .append(yTick.format(value)).append("</text>\n");
        }
        svg.append("""
                <path d="M144 152V672H1130" fill="none" stroke="#658493" stroke-width="1.5"/>
                <text x="637" y="735" font-size="18" text-anchor="middle">Number of independent lead variants</text>
                <text transform="translate(40 412) rotate(-90)" font-size="18" text-anchor="middle">SNP heritability (h²)</text>
                """);
    }
}
