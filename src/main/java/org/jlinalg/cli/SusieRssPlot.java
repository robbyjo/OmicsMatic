/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;

/** Standalone RSS diagnostic. Classification and adjusted scores come from the fitted model. */
final class SusieRssPlot {
    private SusieRssPlot() { }

    private static final String[] LABEL = {
            "Neither flag", "Possible allele switch", "Bonferroni outlier", "Both flags"
    };
    private static final String[] SYMBOL = {
            "<circle r=\"3.2\" fill=\"#386683\" fill-opacity=\"0.66\"/>",
            "<path d=\"M0 -7 L7 0 0 7 -7 0 Z\" fill=\"#BD4600\"/>",
            "<path d=\"M0 -7 L7 6 -7 6 Z\" fill=\"#006F62\"/>",
            "<rect x=\"-6\" y=\"-6\" width=\"12\" height=\"12\" fill=\"#773C98\"/>"
    };

    static void write(Path path, List<String> ids, double[] observed, double[] expected,
                      boolean[] possibleSwitch, boolean[] outlier) throws IOException {
        int n = ids.size();
        if (n != observed.length || n != expected.length || n != possibleSwitch.length || n != outlier.length)
            throw new IOException("RSS plot requires paired scores, identifiers and flags");
        var flagged = new ArrayList<Integer>();
        int[] kind = new int[n], counts = new int[LABEL.length];
        double largest = 1;
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(expected[i]) || !Double.isFinite(observed[i]))
                throw new IOException("RSS plot requires finite scores at row " + (i+1));
            largest = Math.max(largest, Math.max(Math.abs(expected[i]), Math.abs(observed[i])));
            kind[i] = (possibleSwitch[i] ? 1 : 0) + (outlier[i] ? 2 : 0);
            counts[kind[i]]++;
            if (kind[i] != 0) flagged.add(i);
        }
        // Same units on both axes. Reserve a margin around the extreme points.
        double step = Math.pow(10, Math.floor(Math.log10(largest)) - 1);
        double bound = Math.ceil(largest / step / 4) * 4 * step;
        if (!Double.isFinite(bound)) bound = largest;
        var symbols = DecimalFormatSymbols.getInstance(Locale.ROOT);
        var xy = new DecimalFormat("0.###", symbols);
        var score = new DecimalFormat(bound < 10000 ? "0.##" : "0.##E0", symbols);
        var svg = new StringBuilder("""
                <svg xmlns="http://www.w3.org/2000/svg" width="1000" height="728" viewBox="0 0 1000 728"
                     role="img" aria-labelledby="rss-title rss-desc" font-family="Arial, sans-serif"
                     font-size="14" fill="#132E42">
                <title id="rss-title">SuSiE RSS conditional predictions</title>
                <desc id="rss-desc">Each variant compares its conditional expected z score on the horizontal axis
                to its adjusted observed z score on the vertical axis. The dashed diagonal indicates equality.
                Diamonds show possible allele switches, triangles show Bonferroni outliers and squares show both.
                Circles show the remaining variants.</desc>
                <rect width="1000" height="728" fill="#FFFFFF"/>
                <text x="32" y="39" font-weight="bold" font-size="24">Observed and expected z scores</text>
                <rect x="92" y="94" width="560" height="560" fill="#FAFCFE" stroke="#C9D6DE"/>
                <rect x="680" y="94" width="294" height="560" rx="10" fill="#F2F6F9"/>
                """);
        text(svg,32,65,"start",n+" variants   /   "+flagged.size()+" flagged   /   Dashed line indicates equal scores");
        for (int k = -4; k <= 4; k++) {
            int x = 372 + 66*k, y = 374 - 66*k;
            svg.append("<path stroke=\"").append(k == 0 ? "#90A6B6" : "#DFE7ED")
                    .append("\" d=\"M").append(x).append(" 94 v560 M92 ").append(y).append(" h560\"/>\n");
            String tick = score.format(bound * (k / 4.0));
            text(svg,x,675,"middle",tick);
            text(svg,82,y+5,"end",tick);
        }
        svg.append("""
                <path d="M92 654 L652 94" stroke="#596E80" stroke-width="1.5" stroke-dasharray="6 5"/>
                <g font-size="16" font-weight="bold" text-anchor="middle">
                <text x="372" y="706">Conditional expected z</text>
                <text transform="translate(19 374) rotate(-90)">Observed adjusted z</text>
                </g>
                <text x="702" y="127" font-size="17" font-weight="bold">Variant flags</text>
                """);
        // Draw unflagged points first so flagged points remain visible at coincident coordinates.
        for (int c = 0; c < LABEL.length; c++) {
            int y = 157 + c*30;
            marker(svg,c,"707",Integer.toString(y),LABEL[c]);
            text(svg,725,y+5,"start",LABEL[c]);
            text(svg,950,y+5,"end",Integer.toString(counts[c]));
            for (int i = 0; i < n; i++) if (kind[i] == c) {
                String label = ids.get(i)+" | expected "+expected[i]+" | observed "+observed[i]+" | "+LABEL[c];
                marker(svg,c,xy.format(372 + 264*(expected[i]/bound)),xy.format(374 - 264*(observed[i]/bound)),label);
            }
        }
        svg.append("""
                <path d="M702 276 H950" stroke="#C9D6DE"/>
                <text x="702" y="307" font-size="17" font-weight="bold">Largest flagged differences</text>
                """);
        text(svg,702,331,"start",flagged.isEmpty() ? "No variants flagged" : "Expected and observed z");
        flagged.sort(Comparator.comparingDouble((Integer i) -> Math.abs(observed[i]-expected[i])).reversed());
        for (int row = 0; row < Math.min(6,flagged.size()); row++) {
            int i = flagged.get(row), y = 360 + row*47;
            String id = ids.get(i);
            int limit = id.chars().allMatch(ch -> ch < 128) ? 24 : 14;
            String shown = id.codePointCount(0,id.length()) <= limit ? id :
                    id.substring(0,id.offsetByCodePoints(0,limit-1))+"\u2026";
            svg.append("<g><title>").append(xml(id)).append("</title>\n");
            marker(svg,kind[i],"707",Integer.toString(y-4),LABEL[kind[i]]);
            svg.append("<text x=\"725\" y=\"").append(y).append("\" font-family=\"monospace\">")
                    .append(xml(shown)).append("</text>\n");
            text(svg,725,y+18,"start",score.format(expected[i])+"  \u2192  "+score.format(observed[i]));
            svg.append("</g>\n");
        }
        text(svg,684,686,"start","Hover over a point for the variant ID.");
        text(svg,684,706,"start","Review flags before changing any allele.");
        Files.writeString(path,svg.append("</svg>\n"),StandardCharsets.UTF_8);
    }

    private static void marker(StringBuilder svg, int kind, String x, String y, String title) {
        svg.append("<g transform=\"translate(").append(x).append(' ').append(y).append(")\"")
                .append(kind == 0 ? "" : " stroke=\"white\" stroke-width=\"1.2\"")
                .append("><title>").append(xml(title)).append("</title>").append(SYMBOL[kind]).append("</g>\n");
    }

    private static void text(StringBuilder svg, int x, int y, String anchor, String value) {
        svg.append("<text x=\"").append(x).append("\" y=\"").append(y).append("\" text-anchor=\"")
                .append(anchor).append("\">").append(xml(value)).append("</text>\n");
    }

    // Only text nodes receive identifiers. Replace invalid XML controls and unpaired surrogates.
    private static String xml(String value) {
        var escaped = new StringBuilder(value.length());
        value.codePoints().forEach(cp -> {
            switch (cp) {
                case '&' -> escaped.append("&amp;");
                case '<' -> escaped.append("&lt;");
                case '>' -> escaped.append("&gt;");
                case '"' -> escaped.append("&quot;");
                case '\'' -> escaped.append("&apos;");
                default -> escaped.appendCodePoint(cp < 32 || cp >= 0xD800 && cp <= 0xDFFF ||
                        cp == 0xFFFE || cp == 0xFFFF ? 0xFFFD : cp);
            }
        });
        return escaped.toString();
    }
}
