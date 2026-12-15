/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.distribution.TDistribution;

final class Lme4ForestPlot {
    private static final int LEFT = 255, RIGHT = 675, WIDTH = 805;
    private Lme4ForestPlot() {}

    static void write(Path out, List<Lme4ConfidenceIntervals.Interval> intervals, double[] testDfs,
                      String requested, double confidence) throws IOException {
        var indexes = new LinkedHashMap<String, Integer>();
        for (int i = 0; i < intervals.size(); i++) indexes.put(intervals.get(i).term(), i);
        List<String> terms = requested == null
                ? indexes.keySet().stream().filter(s -> !s.equals("(Intercept)")).toList()
                : Arrays.stream(requested.split(",", -1)).map(String::trim).toList();
        if (terms.isEmpty() || !indexes.keySet().containsAll(terms) || new HashSet<>(terms).size() != terms.size())
            throw new IOException("Supply distinct fitted effect names in top-to-bottom order with --terms. Available: "
                    + String.join(", ", indexes.keySet()));
        double lo = 0, hi = 0;
        for (String term : terms) {
            var x = intervals.get(indexes.get(term));
            lo = Math.min(lo, x.lower());
            hi = Math.max(hi, x.upper());
        }
        double raw = (hi - lo) / 4;
        if (!(raw > 0) || !Double.isFinite(raw)) throw new IOException("The fixed-effect interval axis has no representable range");
        double power = Math.pow(10, Math.floor(Math.log10(raw)));
        double fraction = raw / power;
        double step = (fraction <= 1 ? 1 : fraction <= 2 ? 2 : fraction <= 5 ? 5 : 10) * power;
        double min = Math.floor(lo / step) * step, max = Math.ceil(hi / step) * step;
        if (!Double.isFinite(max - min) || !(max > min)) throw new IOException("Rescale the fixed-effect intervals before plotting");
        int baseline = 45 + 37 * terms.size(), height = baseline + 75;
        var svg = new StringBuilder();
        svg.append("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"").append(WIDTH)
                .append("\" height=\"").append(height).append("\" viewBox=\"0 0 ").append(WIDTH).append(' ').append(height)
                .append("\" role=\"img\"><title>Fixed effects and confidence intervals</title>")
                .append("<rect width=\"100%\" height=\"100%\" fill=\"white\"/><g fill=\"#20242a\" font-family=\"sans-serif\" font-size=\"13\">");
        double zero = position(0, min, max);
        svg.append("<path stroke=\"#94a0aa\" stroke-dasharray=\"4 4\" d=\"M").append(zero)
                .append(" 20V").append(baseline).append("\"/>");
        try (var csv = VariantScoreAnalysis.output(out, "forest.tsv", "order", "term", "estimate", "lower", "upper",
                "interval_df", "test_df", "p_value", "label")) {
            for (int order = 0; order < terms.size(); order++) {
                String term = terms.get(order);
                int index = indexes.get(term);
                var x = intervals.get(index);
                double df = testDfs[index];
                double probability = 2 * new TDistribution(df).cumulativeProbability(-Math.abs(x.estimate() / x.standardError()));
                String stars = probability < 0.001 ? " ***" : probability < 0.01 ? " **" : probability < 0.05 ? " *" : "";
                String label = String.format(Locale.ROOT, "%.2f", x.estimate()) + stars;
                csv.printRecord(order + 1, term, x.estimate(), x.lower(), x.upper(), x.df(), df, probability, label);
                int y = 35 + 37 * order;
                svg.append("<g data-term=\"").append(escape(term)).append("\"><text x=\"")
                        .append(LEFT - 12).append("\" y=\"").append(y + 4).append("\" text-anchor=\"end\">")
                        .append(escape(term)).append("</text><line x1=\"").append(position(x.lower(), min, max))
                        .append("\" x2=\"").append(position(x.upper(), min, max)).append("\" y1=\"").append(y)
                        .append("\" y2=\"").append(y).append("\" stroke=\"#223c52\" stroke-width=\"2\"/>")
                        .append("<circle cx=\"").append(position(x.estimate(), min, max)).append("\" cy=\"").append(y)
                        .append("\" r=\"4\"/><text x=\"").append(RIGHT + 12).append("\" y=\"")
                        .append(y + 4).append("\">").append(label).append("</text></g>");
            }
        }
        int tickCount = (int) Math.round((max - min) / step);
        for (int i = 0; i <= tickCount; i++) {
            double v = min + i * step, at = position(v, min, max);
            svg.append("<path stroke=\"#333\" d=\"M").append(at).append(' ').append(baseline).append("v5\"/>")
                    .append("<text x=\"").append(at).append("\" y=\"").append(baseline + 22)
                    .append("\" text-anchor=\"middle\">").append(Double.toString(v)).append("</text>");
        }
        svg.append("<text x=\"").append((LEFT + RIGHT) / 2).append("\" y=\"").append(baseline + 48)
                .append("\" text-anchor=\"middle\">Estimate (").append(String.format(Locale.ROOT, "%.6g", confidence * 100))
                .append("% confidence interval)</text></g></svg>\n");
        Files.writeString(out.resolve("forest.svg"), svg);
    }
    private static double position(double v, double min, double max) {
        return LEFT + (v - min) / (max - min) * (RIGHT - LEFT);
    }
    private static String escape(String value) {
        return value.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;");
    }
}
