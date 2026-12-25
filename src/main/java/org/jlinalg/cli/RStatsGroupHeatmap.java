/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.Locale;
import java.util.Map;

/** Ordered signed significance matrix. Only the visual color scale transforms magnitudes. */
final class RStatsGroupHeatmap {
    private final Map<String, Map<String, Double>> rows = new LinkedHashMap<>();
    private final LinkedHashSet<String> columns = new LinkedHashSet<>();
    private double peak = -1;

    void add(String stratum, String group, double signedNegLogP) throws IOException {
        validate(stratum);
        validate(group);
        if ("stratum".equals(group)) throw new IOException("Rename group stratum to avoid a duplicate heatmap header");
        if (Double.isInfinite(signedNegLogP)) throw new IOException("Infinite heatmap value. Check estimate and SE scales");
        if ((!rows.containsKey(stratum) && rows.size() >= 200) || (!columns.contains(group) && columns.size() >= 50))
            throw new IOException("Heatmaps support 200 strata and 50 groups. Split the table or omit --heatmap");
        var row = rows.computeIfAbsent(stratum, k -> new LinkedHashMap<>());
        if (row.putIfAbsent(group, signedNegLogP) != null)
            throw new IOException("Duplicate heatmap cell. Supply a single estimate per stratum and group");
        columns.add(group);
        if (Double.isFinite(signedNegLogP)) peak = Math.max(peak, Math.abs(signedNegLogP));
    }

    private static void validate(String name) throws IOException {
        if (name == null || name.isBlank() || name.codePoints().anyMatch(c ->
                c < 32 || (c >= 0xd800 && c <= 0xdfff) || c == 0xfffe || c == 0xffff))
            throw new IOException("Use nonblank heatmap labels without control characters or invalid XML characters");
    }

    void write(Path dir) throws IOException {
        if (peak < 0) throw new IOException("No finite heatmap values. Check the coefficient tests or omit --heatmap");
        String[] header = new String[columns.size() + 1];
        header[0] = "stratum";
        int j = 1;
        for (String group : columns) header[j++] = group;
        try (var table = VariantScoreAnalysis.output(dir, "heatmap.tsv", header)) {
            for (var entry : rows.entrySet()) {
                Object[] fields = new Object[header.length];
                fields[0] = entry.getKey();
                j = 1;
                for (String group : columns) fields[j++] = value(entry.getValue().getOrDefault(group, Double.NaN));
                table.printRecord(fields);
            }
        }
        draw(dir.resolve("heatmap.svg"));
    }

    private static String value(double x) {
        return Double.isNaN(x) ? "NA" : Double.toString(x);
    }

    private static String xml(String s) {
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;");
    }

    private static String label(String s, int limit) {
        String shortName = s.codePointCount(0, s.length()) <= limit ? s
                : s.substring(0, s.offsetByCodePoints(0, limit - 1)) + "…";
        return "<title>" + xml(s) + "</title>" + xml(shortName);
    }

    private static String color(double scaled) {
        if (Double.isNaN(scaled)) return "url(#missing)";
        double t = Math.abs(scaled);
        long r = Math.round(247 + ((scaled < 0 ? 31 : 178) - 247) * t);
        long g = Math.round(247 + ((scaled < 0 ? 85 : 34) - 247) * t);
        long b = Math.round(245 + ((scaled < 0 ? 156 : 50) - 245) * t);
        return "rgb(" + r + "," + g + "," + b + ")";
    }

    private static String tile(int x, int y, int width, int height, String fill, String title) {
        return "<rect x='" + x + "' y='" + y + "' width='" + width + "' height='" + height
                + "' rx='2' fill='" + fill + "'><title>" + title + "</title></rect>\n";
    }

    private void draw(Path path) throws IOException {
        int longest = rows.keySet().stream().mapToInt(s -> s.codePointCount(0, s.length())).max().orElse(0);
        int groupLength = columns.stream().mapToInt(s -> s.codePointCount(0, s.length())).max().orElse(0);
        int left = 36 + 9 * Math.min(longest, 34);
        int top = 142 + 9 * Math.min(groupLength, 24);
        int width = Math.max(750, left + 54 * columns.size() + 100);
        int height = top + 24 * rows.size() + 28;
        double scale = peak == 0 ? 1 : peak;
        try (var svg = Files.newBufferedWriter(path, StandardOpenOption.CREATE_NEW)) {
            svg.write("<svg xmlns='http://www.w3.org/2000/svg' width='" + width + "' height='" + height
                    + "' viewBox='0 0 " + width + " " + height + "' role='img' aria-labelledby='heading meaning'>\n");
            svg.write("""
                    <title id="heading">Signed significance by stratum and group</title>
                    <desc id="meaning">Blue indicates a negative estimate and red a positive estimate. Hatched cells are unavailable. Exact values are in heatmap.tsv.</desc>
                    <defs><pattern id="missing" width="6" height="6" patternUnits="userSpaceOnUse">
                    <rect width="6" height="6" fill="#e2e6eb"/><path d="M0 6L6 0" stroke="#9ba6b2"/></pattern></defs>
                    <rect width="100%" height="100%" fill="white"/>
                    <g font-family="sans-serif" font-size="12" fill="#26394d">
                    <text x="24" y="32" font-size="20" font-weight="bold">Signed significance by stratum and group</text>
                    <text x="24" y="56">Sign of estimate × −log₁₀(p) · Color intensity follows the square root of the absolute value</text>
                    """);
            for (int j = 0; j < 6; j++) {
                int x = 24 + j * 119;
                double tick = j == 5 ? Double.NaN : (j - 2) / 2.0;
                String text = j == 5 ? "NA" : j == 2 ? "0"
                        : String.format(Locale.ROOT, "%.3g", tick * Math.abs(tick) * scale);
                svg.write(tile(x, 72, 26, 16, color(tick), text));
                svg.write("<text x='" + (x + 33) + "' y='85'>" + text + "</text>\n");
            }
            svg.write("<path d='M24 104H" + (width - 24) + "' stroke='#d2dce5'/>\n");
            svg.write("<g font-family='monospace'>\n");
            int x = left;
            for (String group : columns) {
                svg.write("<text transform='translate(" + (x + 27) + " " + (top - 10)
                        + ") rotate(-60)'>" + label(group, 24) + "</text>\n");
                x += 54;
            }
            int y = top;
            for (var entry : rows.entrySet()) {
                String stratum = entry.getKey();
                svg.write("<text x='" + (left - 10) + "' y='" + (y + 15) + "' text-anchor='end'>"
                        + label(stratum, 34) + "</text>\n");
                x = left;
                for (String group : columns) {
                    double v = entry.getValue().getOrDefault(group, Double.NaN);
                    double signed = Math.copySign(Math.sqrt(Math.abs(v) / scale), v);
                    svg.write(tile(x, y, 52, 22, color(signed), xml(stratum) + " · " + xml(group) + " · " + value(v)));
                    x += 54;
                }
                y += 24;
            }
            svg.write("</g></g></svg>\n");
        }
    }
}
