/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.enrichment;

import java.math.BigDecimal;
import java.math.MathContext;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Plot data for one gene set. Follows enrichplot 1.24.4 gseaplot / gsInfo
 * and DOSE 3.30.5 gseaScores. The ranked result supplies the reported ES.
 * This calculation does not estimate a null distribution or a normalized ES.
 */
public final class GseaPlot {
    private GseaPlot() { }

    /** A one-based point and the limits of its vertical membership tick. */
    public record Row(int rank, String gene, double metric, boolean hit,
                      double runningScore, double ymin, double ymax) { }

    /** The derived ES and the reported ES can have different locations. */
    public record Result(List<Row> rows, double score, int markerRank, double reportedEs) {
        public Result {
            rows = List.copyOf(rows);
            if (rows.size() < 2 || markerRank < 1 || markerRank > rows.size()
                    || !Double.isFinite(score) || !Double.isFinite(reportedEs))
                throw new IllegalArgumentException("Invalid score, ranking or marker position");
        }
    }

    // R sums the normalized increments in separate hit and miss accumulators.
    private static final class Sum {
        double total, correction;
        void add(double x) {
            double next = total + x;
            correction += total >= x ? (total - next) + x : (x - next) + total;
            total = next;
        }
        double value() { return total + correction; }
    }

    /** Keep input order for ties. Membership is the distinct intersection with the ranking. */
    public static Result calculate(List<String> genes, double[] metric, Collection<String> geneSet,
                                   double exponent, double reportedEs) {
        if (genes == null || metric == null || geneSet == null || metric.length < 2 || genes.size() != metric.length)
            throw new IllegalArgumentException("Supply a ranking of at least two genes with one statistic per gene");
        if (!Double.isFinite(exponent) || exponent < 0 || !Double.isFinite(reportedEs))
            throw new IllegalArgumentException("Require a finite nonnegative exponent and finite reported ES");
        Set<String> members = new HashSet<>();
        for (String gene : geneSet) members.add(identifier(gene));
        int n = metric.length, hits = 0;
        String[] names = genes.toArray(String[]::new);
        Set<String> seen = new HashSet<>();
        Sum mass = new Sum();
        boolean[] hit = new boolean[n];
        double[] walk = new double[n];
        for (int i = 0; i < n; i++) {
            if (!seen.add(identifier(names[i])))
                throw new IllegalArgumentException("Duplicate ranked gene at rank " + (i + 1));
            if (!Double.isFinite(metric[i]) || (i > 0 && metric[i] > metric[i - 1]))
                throw new IllegalArgumentException("Ranking must be finite and in descending order");
            hit[i] = members.contains(names[i]);
            if (hit[i]) {
                hits++;
                walk[i] = Math.pow(Math.abs(metric[i]), exponent);
                mass.add(walk[i]);
            }
        }
        if (hits == 0 || hits == n)
            throw new IllegalArgumentException("The intersection must contain at least one hit and leave at least one miss");
        double nr = mass.value();
        if (!Double.isFinite(nr) || nr <= 0)
            throw new IllegalArgumentException("Hit weights sum to zero or a nonfinite value. Check the statistics and exponent.");

        Sum phit = new Sum(), pmiss = new Sum();
        double step = 1.0 / (n - hits);
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        int marker = 0;
        for (int i = 0; i < n; i++) {
            if (hit[i]) phit.add(walk[i] / nr);
            else pmiss.add(step);
            walk[i] = phit.value() - pmiss.value();
            max = Math.max(max, walk[i]);
            min = Math.min(min, walk[i]);
            // which.min chooses the earliest closest point, including a miss.
            if (Math.abs(walk[i] - reportedEs) < Math.abs(walk[marker] - reportedEs)) marker = i;
        }
        double half = (max - min) / 20;
        List<Row> rows = new ArrayList<>(n);
        for (int i = 0; i < n; i++)
            rows.add(new Row(i + 1, names[i], metric[i], hit[i], walk[i],
                    hit[i] ? -half : 0, hit[i] ? half : 0));
        return new Result(rows, Math.abs(max) > Math.abs(min) ? max : min, marker + 1, reportedEs);
    }

    private static String identifier(String gene) {
        if (gene == null || gene.isBlank() || !gene.equals(gene.strip()) || gene.chars().anyMatch(Character::isISOControl))
            throw new IllegalArgumentException("Use nonblank gene IDs without surrounding whitespace or control characters");
        return gene;
    }

    private static final int LEFT = 112, RIGHT = 982, HEIGHT = 210;

    /** Draw the classic gseaplot panels. Coordinates are returned separately in Result.rows(). */
    public static String svg(Result r, String title, String by) {
        if (r == null || title == null || by == null || !Set.of("all", "runningScore", "preranked").contains(by))
            throw new IllegalArgumentException("Supply a result, title and mode all, runningScore or preranked");
        boolean both = by.equals("all");
        int height = both ? 718 : 420;
        String label = title.isBlank() ? "Gene set enrichment" : escape(title);
        StringBuilder b = new StringBuilder();
        b.append("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1024 ").append(height)
                .append("\" width=\"1024\" height=\"").append(height)
                .append("\" role=\"img\" aria-labelledby=\"figure-title figure-details\"")
                .append(" font-family=\"Arial, Helvetica, sans-serif\" fill=\"#1b3040\">\n")
                .append("<title id=\"figure-title\">").append(label).append("</title>\n")
                .append("<desc id=\"figure-details\">").append(r.rows().size()).append(" ranked genes. ")
                .append("Black strokes indicate gene set members.");
        if (!by.equals("preranked"))
            b.append(" The dashed line at rank ").append(r.markerRank())
                    .append(" marks the first running score closest to the reported enrichment score of ")
                    .append(r.reportedEs()).append('.');
        b.append("</desc>\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n")
                .append("<text x=\"512\" y=\"42\" text-anchor=\"middle\" font-size=\"26\" font-weight=\"bold\"");
        if (title.codePointCount(0, title.length()) > 36)
            b.append(" textLength=\"910\" lengthAdjust=\"spacingAndGlyphs\"");
        b.append('>').append(label).append("</text>\n");
        if (!by.equals("runningScore")) panel(b, r, false, 118, !both);
        if (!by.equals("preranked")) panel(b, r, true, both ? 416 : 118, true);
        b.append("<text x=\"547\" y=\"").append(height - 23)
                .append("\" text-anchor=\"middle\" font-size=\"17\">Position in the Ranked List of Genes</text>\n");
        return b.append("</svg>\n").toString();
    }

    private static void panel(StringBuilder b, Result r, boolean running, int top, boolean labels) {
        int n = r.rows().size();
        double lo = 0, hi = 0;
        int count = 0;
        for (Row row : r.rows()) {
            if (row.hit()) count++;
            if (running) {
                lo = Math.min(lo, Math.min(row.runningScore(), row.ymin()));
                hi = Math.max(hi, Math.max(row.runningScore(), row.ymax()));
            } else if (row.hit()) {
                lo = Math.min(lo, row.metric());
                hi = Math.max(hi, row.metric());
            }
        }
        if (hi == lo) { lo = -1; hi = 1; }
        Axis axis = new Axis(lo, hi, Math.max(-lo, hi), top);
        b.append("<g id=\"").append(running ? "runningScore" : "preranked").append("\">\n")
                .append("<text x=\"112\" y=\"").append(top - 22)
                .append("\" font-size=\"19\" font-weight=\"bold\">")
                .append(running ? "Running Enrichment Score" : "Ranked List Metric").append("</text>\n")
                .append("<text x=\"982\" y=\"").append(top - 22)
                .append("\" font-size=\"15\" text-anchor=\"end\" fill=\"#405a6a\">");
        if (running) b.append("Reported ES ").append(tick(r.reportedEs())).append(" &#183; rank ").append(r.markerRank());
        else b.append(count).append(" of ").append(n).append(" ranked genes in set");
        b.append("</text>\n");
        double step = interval(axis.scale() / 4);
        double first = Math.ceil(lo / step), last = Math.floor(hi / step);
        for (double k = first; k <= last; k++) {
            double value = k * step, y = axis.y(value);
            b.append("<path stroke=\"").append(k == 0 ? "#566a78" : "#dfe6ea").append("\" d=\"M112 ")
                    .append(y).append("H982\"/>\n<text x=\"98\" y=\"").append(px(y + 5))
                    .append("\" text-anchor=\"end\" font-size=\"14\" fill=\"#405a6a\">")
                    .append(tick(value)).append("</text>\n");
        }
        int start = running ? 1 : 0;
        double dx = (RIGHT - LEFT) / (double) (n - start);
        if (labels) {
            int every = Math.max(1, (int)Math.ceil(interval((n - start) / 8.0)));
            if (start == 1 && every > 1) rankTick(b, LEFT, top, 1);
            for (long k = 0; k <= n; k += every) {
                if (k >= start && (k == n || n - k >= every / 2.0))
                    rankTick(b, px(LEFT + (k - start) * dx), top, (int) k);
            }
            if (n % every != 0) rankTick(b, RIGHT, top, n);
        }
        for (Row row : r.rows()) {
            if (!row.hit()) continue;
            double x = px(LEFT + (row.rank() - start) * dx);
            b.append("<line class=\"").append(running ? "score-hit" : "metric-hit")
                    .append("\" data-rank=\"").append(row.rank()).append("\" x1=\"").append(x)
                    .append("\" x2=\"").append(x).append("\" y1=\"")
                    .append(axis.y(running ? row.ymin() : row.metric())).append("\" y2=\"")
                    .append(axis.y(running ? row.ymax() : 0)).append("\" stroke=\"black\"/>\n");
        }
        if (running) {
            b.append("<polyline id=\"score-curve\" stroke=\"green\" stroke-width=\"2.5\"")
                    .append(" stroke-linejoin=\"round\" fill=\"none\" points=\"");
            for (Row row : r.rows())
                b.append(px(LEFT + (row.rank() - 1) * dx)).append(',').append(axis.y(row.runningScore())).append(' ');
            double x = px(LEFT + (r.markerRank() - 1) * dx);
            b.append("\"/>\n<line id=\"es-marker\" data-rank=\"").append(r.markerRank())
                    .append("\" x1=\"").append(x).append("\" x2=\"").append(x)
                    .append("\" y1=\"").append(top).append("\" y2=\"").append(top + HEIGHT)
                    .append("\" stroke=\"#FA5860\" stroke-width=\"2\" stroke-dasharray=\"7 5\"/>\n");
        }
        b.append("</g>\n");
    }

    private static void rankTick(StringBuilder b, double x, int top, int rank) {
        b.append("<text x=\"").append(x).append("\" y=\"").append(top + HEIGHT + 26)
                .append("\" text-anchor=\"middle\" font-size=\"14\" fill=\"#405a6a\">")
                .append(rank).append("</text>\n");
    }

    private record Axis(double low, double high, double scale, int top) {
        double y(double value) {
            double fraction = (high / scale - value / scale) / (high / scale - low / scale);
            return px(top + 6 + (HEIGHT - 12) * fraction);
        }
    }

    private static double interval(double desired) {
        double base = Math.pow(10, Math.floor(Math.log10(desired)));
        if (base == 0) return Double.MIN_VALUE;
        double ratio = desired / base;
        return base * (ratio <= 1 ? 1 : ratio <= 2 ? 2 : ratio <= 5 ? 5 : 10);
    }

    private static String tick(double x) {
        BigDecimal rounded = BigDecimal.valueOf(x).round(new MathContext(4)).stripTrailingZeros();
        return Math.abs(x) < 1e6 && Math.abs(x) >= 1e-4 ? rounded.toPlainString() : rounded.toString();
    }

    private static double px(double v) { return Math.round(v * 1000) / 1000.0; }

    private static String escape(String s) {
        if (s.codePoints().anyMatch(c -> c < 32 && c != 9 && c != 10 && c != 13
                || c >= 0xd800 && c <= 0xdfff || c == 0xfffe || c == 0xffff))
            throw new IllegalArgumentException("Title contains an invalid XML character");
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                .replace("\"", "&quot;").replace("'", "&apos;");
    }
}
