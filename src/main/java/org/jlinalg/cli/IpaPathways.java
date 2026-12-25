/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.field;
import static org.jlinalg.cli.FollowupSupport.finite;

/** Analyze an existing, BH-adjusted canonical pathway export. */
final class IpaPathways {
    private IpaPathways() {}
    static final String NA = "NA";
    static final List<String> PARTS = List.of("down", "unchanged", "up", "outside");
    private static final Pattern COUNT = Pattern.compile("([0-9]+)/([0-9]+)(?: \\(([0-9]{1,3})%\\))?");
    private static final Set<String> MISSING = Set.of("", "NA", "NaN", "#NUM!");
    private static final double ROUNDING = 0.000500001;

    record Row(String contrast, String pathway, double score, double ratio, String z, String activation,
               int overlap, Integer total, boolean consistent, String ratioMatch) {
        boolean significant(double cutoff) { return score > cutoff; }
        boolean directional() { return activation.equals("POSITIVE") || activation.equals("NEGATIVE"); }
        boolean missing() { return activation.equals("UNAVAILABLE"); }
        boolean needsReview() { return !consistent || ratioMatch.equals("false"); }
    }

    static Row parse(CSVRecord row, double threshold) throws IOException {
        String contrast = field(row, "contrast");
        String pathway = field(row, "pathway");
        String key = contrast + " / " + pathway;
        double score = finite(field(row, "neglog10_bh"), "neglog10_bh");
        double ratio = finite(field(row, "ratio"), "ratio");
        if (score < 0 || ratio < 0 || ratio > 1)
            throw new IOException("Expected a nonnegative score and a ratio in [0,1] for " + key);
        String z = row.get("z_score");
        String activation = "UNAVAILABLE";
        if (!MISSING.contains(z)) {
            double signed = finite(z, "z_score");
            activation = signed >= threshold ? "POSITIVE" : signed <= -threshold ? "NEGATIVE" : "SUBTHRESHOLD";
        }
        String[] labels = field(row, "molecules").split(",", -1);
        var unique = new HashSet<String>();
        for (String molecule : labels) {
            String label = molecule.strip();
            if (label.isEmpty() || label.equals(NA) || !unique.add(label))
                throw new IOException("Missing or repeated molecule in " + key + ". Check the original list");
        }
        Integer total = null;
        long sum = 0, hits = 0;
        int supplied = 0;
        for (String part : PARTS) {
            if (!row.isMapped(part) || NA.equals(row.get(part)) || row.get(part).isEmpty()) continue;
            var match = COUNT.matcher(row.get(part));
            if (!match.matches()) throw new IOException("Expected count/total or count/total (percent%) for " + part + " in " + key);
            int count = Integer.parseInt(match.group(1)), denominator = Integer.parseInt(match.group(2));
            if (denominator == 0 || count > denominator || (total != null && total != denominator)
                    || (match.group(3) != null && Integer.parseInt(match.group(3)) > 100))
                throw new IOException("Invalid count, denominator or percentage for " + key);
            total = denominator;
            sum += count;
            if (!part.equals("outside")) hits += count;
            supplied++;
        }
        if (supplied > 0 && supplied != PARTS.size()) throw new IOException("Supply all four categories or none for " + key);
        boolean consistent = total == null || (sum == total && hits == labels.length);
        String ratioMatch = total == null ? NA : Boolean.toString(Math.abs(ratio - (double)hits / total) <= ROUNDING);
        return new Row(contrast, pathway, score, ratio, z, activation, labels.length, total, consistent, ratioMatch);
    }

    static void summarize(Collection<Row> rows, double cutoff, VariantScoreAnalysis.TableWriter table,
                          VariantScoreAnalysis.TableWriter summary, List<String> warnings) throws IOException {
        var sorted = new ArrayList<>(rows);
        sorted.sort(Comparator.comparingDouble(Row::score).reversed().thenComparing(Row::pathway));
        int position = 0, rank = 0, significant = 0, positive = 0, negative = 0, missing = 0, review = 0, underflow = 0;
        double previous = -1;
        String contrast = sorted.get(0).contrast();
        for (var x : sorted) {
            position++;
            if (x.score() != previous) rank = position;
            previous = x.score();
            double bh = Math.pow(10, -x.score());
            if (bh == 0) underflow++;
            boolean selected = x.significant(cutoff);
            if (selected) {
                significant++;
                if (x.activation().equals("POSITIVE")) positive++;
                if (x.activation().equals("NEGATIVE")) negative++;
            }
            if (x.needsReview()) review++;
            if (x.missing()) missing++;
            table.printRecord(contrast, x.pathway(), rank, x.score(), bh == 0 ? NA : Double.toString(bh),
                    x.z(), selected, x.activation(), x.overlap(), x.total() == null ? NA : x.total().toString(),
                    x.ratioMatch(), x.ratio(), x.total() == null ? NA : Boolean.toString(x.consistent()),
                    x.needsReview() ? "REVIEW" : x.total() == null ? "NO_COUNTS" : "CONSISTENT");
        }
        summary.printRecord(contrast, position, significant, positive, negative, missing, review, underflow);
        if (missing > 0) warnings.add(contrast + " has " + missing + " unavailable Z scores. Retain those as unknown when comparing direction.");
        if (review > 0) warnings.add(contrast + " has " + review + " count or ratio disagreements. Inspect REVIEW rows and the original export.");
        if (underflow > 0) warnings.add(contrast + " has " + underflow + " adjusted values too small to represent. Read neglog10_bh instead.");
    }
}
