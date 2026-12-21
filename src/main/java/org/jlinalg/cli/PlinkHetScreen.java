/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.PlinkBedDataset;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-sided review of observed heterozygosity fractions within declared sample groups. */
final class PlinkHetScreen {
    private PlinkHetScreen() {}

    private record Id(String fid, String iid) {}

    private static final class Group {
        // Use exact decimal sums of the reported rates. Compare squared deviations
        // before rounding, so equality at a requested boundary is order independent.
        BigDecimal sum = BigDecimal.ZERO, squares = BigDecimal.ZERO;
        BigDecimal count, divisor, threshold;
        double mean = Double.NaN, sd = Double.NaN;
        int usable, missing, keep, review, unresolved;

        void add(double rate) throws IOException {
            if (Double.isNaN(rate)) {
                missing++;
                return;
            }
            if (rate < 0 || rate > 1) throw new IOException("HET_RATE must be a fraction in [0,1]");
            BigDecimal x = BigDecimal.valueOf(rate);
            sum = sum.add(x);
            squares = squares.add(x.multiply(x));
            usable++;
        }

        void finish(boolean sample, BigDecimal cutoff) {
            if (usable == 0) return;
            count = BigDecimal.valueOf(usable);
            mean = sum.divide(count, MathContext.DECIMAL128).doubleValue();
            if (usable < 2) return;
            // Variance = (n * sum(x^2) - sum(x)^2) / (n * divisor).
            BigDecimal centered = count.multiply(squares).subtract(sum.multiply(sum));
            divisor = BigDecimal.valueOf(sample ? usable - 1 : usable);
            sd = centered.divide(count.multiply(divisor), MathContext.DECIMAL128)
                    .sqrt(MathContext.DECIMAL128).doubleValue();
            threshold = cutoff.pow(2).multiply(count).multiply(centered);
        }

        String status() {
            if (usable < 2) return "TOO_FEW";
            return sd == 0 ? "ZERO_SD" : "OK";
        }
    }

    private static String[] labels(AnalysisFileSupport.Pin pin,
                                   List<PlinkBedDataset.Sample> samples, int[] selected) throws IOException {
        String[] result = new String[selected.length];
        if (pin == null) {
            Arrays.fill(result, "ALL");
            return result;
        }
        var remaining = new HashMap<Id,Integer>();
        for (int i = 0; i < selected.length; i++) {
            var sample = samples.get(selected[i]);
            remaining.put(new Id(sample.familyId(), sample.individualId()), i);
        }
        try (var reader = FollowupSupport.textReader(pin.path())) {
            if (!"FID\tIID\tGROUP".equals(reader.readLine()))
                throw new IOException("Use the exact tab-separated header FID IID GROUP in --groups");
            int lineNo = 1;
            for (String line; (line = reader.readLine()) != null;) {
                lineNo++;
                String[] row = line.split("\t", -1);
                if (row.length != 3 || row[2].isBlank() || !row[2].equals(row[2].strip())
                        || row[2].codePoints().anyMatch(Character::isISOControl) || line.indexOf('\ufffd') >= 0)
                    throw new IOException("Check columns and group label at --groups line " + lineNo);
                Integer index = remaining.remove(new Id(row[0], row[1]));
                if (index == null)
                    throw new IOException("Duplicate or unselected FID/IID at --groups line " + lineNo);
                result[index] = row[2];
            }
        }
        if (!remaining.isEmpty())
            throw new IOException("Supply one --groups row per retained sample. Missing " + remaining.size());
        return result;
    }

    private static String value(double x) {
        return Double.isNaN(x) ? "NA" : Double.toString(x);
    }

    static void write(Path dir, Map<String,String> opts, Map<String,Object> manifest, List<String> warnings,
                      List<PlinkBedDataset.Sample> samples, int[] selected, double[] rates) throws IOException {
        String sd = opts.get("sd"), boundary = opts.getOrDefault("boundary", "strict");
        if (!"sample".equals(sd) && !"population".equals(sd))
            throw new IOException("Choose --sd sample or population");
        if (!"strict".equals(boundary) && !"inclusive".equals(boundary))
            throw new IOException("Choose --boundary strict or inclusive");
        BigDecimal cutoff;
        try {
            cutoff = new BigDecimal(opts.getOrDefault("cutoff", ""));
            if (!(cutoff.doubleValue() > 0) || !Double.isFinite(cutoff.doubleValue()))
                throw new NumberFormatException();
        } catch (NumberFormatException ex) {
            throw new IOException("Specify a finite positive --cutoff in SD units");
        }
        if (rates.length != selected.length || selected.length == 0)
            throw new IOException("Supply one heterozygosity rate per retained sample");

        var pin = opts.containsKey("groups") ? AnalysisFileSupport.input(opts, "groups") : null;
        String[] labels = labels(pin, samples, selected);
        var groups = new LinkedHashMap<String,Group>();
        for (int i = 0; i < selected.length; i++)
            groups.computeIfAbsent(labels[i], key -> new Group()).add(rates[i]);
        for (Group g : groups.values()) g.finish(sd.equals("sample"), cutoff);

        int noCalls = 0, withheld = 0, flagged = 0;
        try (var screen = output(dir, "screen.tsv", "FID", "IID", "GROUP", "HET_RATE", "MEAN", "SD", "Z", "DECISION");
             var summary = output(dir, "groups.tsv", "GROUP", "N", "USABLE", "MEAN", "SD", "KEEP",
                     "REVIEW", "NO_CALLS", "UNRESOLVED", "STATUS")) {
            for (int i = 0; i < selected.length; i++) {
                var person = samples.get(selected[i]);
                var g = groups.get(labels[i]);
                double z = Double.NaN;
                String decision;
                if (Double.isNaN(rates[i])) {
                    decision = "NO_CALLS";
                    noCalls++;
                } else if (!(g.sd > 0)) {
                    decision = "UNRESOLVED";
                    g.unresolved++;
                    withheld++;
                } else {
                    BigDecimal delta = BigDecimal.valueOf(rates[i]).multiply(g.count).subtract(g.sum);
                    z = delta.doubleValue() / g.usable / g.sd;
                    int cmp = delta.pow(2).multiply(g.divisor).compareTo(g.threshold);
                    if (cmp > 0 || (cmp == 0 && boundary.equals("inclusive"))) {
                        decision = "REVIEW";
                        g.review++;
                        flagged++;
                    } else {
                        decision = "KEEP";
                        g.keep++;
                    }
                }
                screen.printRecord(person.familyId(), person.individualId(), labels[i], value(rates[i]),
                        value(g.mean), value(g.sd), value(z), decision);
            }
            for (var e : groups.entrySet()) {
                var g = e.getValue();
                summary.printRecord(e.getKey(), g.usable + g.missing, g.usable, value(g.mean), value(g.sd),
                        g.keep, g.review, g.missing, g.unresolved, g.status());
            }
        }
        if (pin != null) {
            pin.check();
            manifest.put("groups_sha256", pin.sha256());
        }
        manifest.put("screen_sd", sd);
        manifest.put("screen_cutoff", cutoff.doubleValue());
        manifest.put("screen_boundary", boundary);
        manifest.put("screen_groups", groups.size());
        if (noCalls > 0)
            warnings.add("NO_CALLS for " + noCalls + " samples. Check genotype availability and marker selection.");
        if (withheld > 0)
            warnings.add("UNRESOLVED for " + withheld + " samples. Check groups.tsv for fewer than two usable rates or zero SD.");
        if (flagged > 0)
            warnings.add("REVIEW for " + flagged + " samples. Check screen.tsv and group assignments. No automatic exclusions.");
    }
}
