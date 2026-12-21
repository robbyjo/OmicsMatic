/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P042 Figure 5A. Timing on annotated mutation rows, before clinical joins and survival analysis. */
final class SequenzaPeaks {
    private SequenzaPeaks() {}

    private static final Pattern AUTOSOME = Pattern.compile("chr([1-9]|1[0-9]|2[0-2])");
    private static final Pattern DECIMAL = Pattern.compile(
            "(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?");
    private static final long PADDING = 1_000_000L;

    private record Peak(String chrom, int start, int end) {
        boolean within(Peak centromere) {
            return chrom.equals(centromere.chrom) && start >= centromere.start - PADDING
                    && end <= centromere.end + PADDING;
        }
    }

    private record Key(Peak peak, String tumor) {}
    private record Counts(int mutations, double meanCN, double cutoff, int pre, int post,
                          int paperPost, int unclassified, double percent,
                          double preClock, double postClock, double ratio) {}

    private static final class Group {
        private BigDecimal sum = BigDecimal.ZERO;
        private final List<Double> mutations = new ArrayList<>();

        void add(double major, double mutation) {
            sum = sum.add(new BigDecimal(major));
            mutations.add(mutation);
        }

        Counts counts(double percent) throws IOException {
            // timing_analysis.R lines 61-66 average over mutation rows, without deduplication.
            // Divide before rounding the sum to double. A one-ulp shift can turn a tie into PRE.
            double mean = sum.divide(BigDecimal.valueOf(mutations.size()), MathContext.DECIMAL128).doubleValue();
            if (!Double.isFinite(mean)) throw new IOException("Check the scale of mean_majCN");
            double cutoff = mean * 0.75;
            int pre = 0, paperPost = 0;
            for (double copy : mutations) {
                if (copy > cutoff) pre++;
                else if (copy > 0.75 && copy < cutoff) paperPost++;
            }
            int post = mutations.size() - pre;
            double before = pre * percent / 100;
            double after = post * percent / 100;
            double ratio = before + after > 0 ? before / (before + after) : Double.NaN;
            return new Counts(mutations.size(), mean, cutoff, pre, post, paperPost,
                    post - paperPost, percent, before, after, ratio);
        }
    }

    private record Stratum(int n, double low, double high) {
        static Stratum summarize(List<Double> ratios) {
            int n = ratios.size();
            if (n <= 30 || ratios.stream().anyMatch(x -> !Double.isFinite(x)))
                return new Stratum(n, Double.NaN, Double.NaN);
            ratios.sort(Double::compare);
            return new Stratum(n, quantile(ratios, 0.10), quantile(ratios, 0.90));
        }

        // R quantile(type = 7) uses a one-based fractional index.
        private static double quantile(List<Double> x, double probability) {
            double index = 1 + (x.size() - 1) * probability;
            int lower = (int) index;
            double left = x.get(lower - 1), right = x.get(lower);
            if (left == right) return left;
            double fraction = index - lower;
            return (1 - fraction) * left + fraction * right;
        }

        String status(double ratio) {
            if (n <= 30) return "N_LE_30";
            if (!Double.isFinite(low)) return "INCOMPLETE_RATIOS";
            return ratio > low && ratio < high ? "RETAINED" : "OUTSIDE_QUANTILES";
        }
    }

    private static IOException invalid(CSVRecord row, String reason) {
        return new IOException("Data row " + row.getRecordNumber() + " " + reason);
    }

    private static int coordinate(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        if (s.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try {
                int v = Integer.parseInt(s);
                if (v > 0) return v;
            } catch (NumberFormatException overflow) { /* Give the column and row only. */ }
        }
        throw invalid(row, "requires a positive integer coordinate in " + name);
    }

    private static Peak peak(CSVRecord row, boolean centromere) throws IOException {
        String chrom = field(row, centromere ? "chromosome" : "chrom");
        if (!AUTOSOME.matcher(chrom).matches() && !chrom.equals("chrX") && !chrom.equals("chrY"))
            throw invalid(row, "requires chr1 through chr22, chrX or chrY");
        int start = coordinate(row, centromere ? "exclude_start" : "start");
        int end = coordinate(row, centromere ? "exclude_end" : "end");
        if (end < start) throw invalid(row, "has reversed coordinates");
        return new Peak(chrom, start, end);
    }

    private static String tumor(CSVRecord row) throws IOException {
        String id = field(row, "tumor_id");
        if (id.equals("NA") || id.equals("-") || id.codePoints().anyMatch(
                c -> Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c)))
            throw invalid(row, "requires a tumor_id without whitespace");
        return id;
    }

    private static double measurement(CSVRecord row, String name) throws IOException {
        String value = field(row, name);
        if (DECIMAL.matcher(value).matches()) {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x)) return x;
        }
        throw invalid(row, "requires a finite nonnegative decimal in " + name);
    }

    private static Map<String, Double> signatures(Pin source) throws IOException {
        Map<String, Double> values = new HashMap<>();
        try (var in = open(source.path(), "tumor_id", "v3_1")) {
            for (var row : in) {
                String id = tumor(row);
                String s = row.get("v3_1");
                double x = s.isEmpty() || s.equals("NA") ? Double.NaN : measurement(row, "v3_1");
                if (x > 100) throw invalid(row, "requires v3_1 in percent from 0 to 100");
                if (values.putIfAbsent(id, x) != null) throw invalid(row, "repeats a signature tumor_id");
            }
        }
        return values;
    }

    private static Map<Peak, String> descriptors(Pin source) throws IOException {
        Map<Peak, String> labels = new HashMap<>();
        try (var in = open(source.path(), "Descriptor", "chrom", "start", "end")) {
            for (var row : in) {
                Peak key = peak(row, false);
                String label = field(row, "Descriptor");
                if (label.equals("NA") || label.codePoints().anyMatch(Character::isISOControl))
                    throw invalid(row, "requires a valid Descriptor");
                if (labels.putIfAbsent(key, label) != null)
                    throw invalid(row, "repeats a descriptor location. Provide one mapping per peak");
            }
        }
        return labels;
    }

    private static List<Peak> centromeres(Pin source) throws IOException {
        List<Peak> intervals = new ArrayList<>();
        try (var in = open(source.path(), "chromosome", "exclude_start", "exclude_end")) {
            for (var row : in) intervals.add(peak(row, true));
        }
        return intervals;
    }

    private static Object value(double x) {
        return Double.isFinite(x) ? x : "NA";
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        Pin source = input(opts, "input");
        meta.put("input_sha256", source.sha256());
        var auxiliary = new LinkedHashMap<String, Pin>();
        for (String key : List.of("centromeres", "signatures", "descriptors")) {
            if (!opts.containsKey(key)) continue;
            Pin pin = input(opts, key);
            auxiliary.put(key, pin);
            meta.put(key + "_sha256", pin.sha256());
        }
        List<Peak> masks = auxiliary.containsKey("centromeres")
                ? centromeres(auxiliary.get("centromeres")) : List.of();
        Map<String, Double> sbs1 = auxiliary.containsKey("signatures")
                ? signatures(auxiliary.get("signatures")) : Map.of();
        Map<Peak, String> labels = auxiliary.containsKey("descriptors")
                ? descriptors(auxiliary.get("descriptors")) : Map.of();

        Map<Key, Group> groups = new LinkedHashMap<>();
        int excluded = 0, rows = 0;
        try (var in = open(source.path(), "chrom", "start", "end", "tumor_id", "mean_majCN",
                "#CHROM", "POS", "mutCN")) {
            for (var row : in) {
                rows++;
                Peak p = peak(row, false);
                if (!AUTOSOME.matcher(p.chrom).matches() || !field(row, "#CHROM").equals(p.chrom))
                    throw invalid(row, "requires matching chrom and #CHROM from chr1 through chr22");
                int pos = coordinate(row, "POS");
                if (pos <= p.start || pos >= p.end)
                    throw invalid(row, "requires start < POS < end");
                Key key = new Key(p, tumor(row));
                double major = measurement(row, "mean_majCN");
                double mutation = measurement(row, "mutCN");
                if (masks.stream().anyMatch(p::within)) {
                    excluded++;
                    continue;
                }
                groups.computeIfAbsent(key, k -> new Group()).add(major, mutation);
            }
        }
        Map<Key, Counts> results = new LinkedHashMap<>();
        Map<String, List<Double>> byLabel = new HashMap<>();
        int missing = 0, zero = 0, unlabelled = 0, unclassified = 0;
        for (var entry : groups.entrySet()) {
            Key key = entry.getKey();
            Counts counts = entry.getValue().counts(sbs1.getOrDefault(key.tumor, Double.NaN));
            results.put(key, counts);
            if (Double.isNaN(counts.percent)) missing++;
            else if (counts.percent == 0) zero++;
            unclassified += counts.unclassified;
            String descriptor = labels.get(key.peak);
            if (descriptor == null) unlabelled++;
            else byLabel.computeIfAbsent(descriptor, k -> new ArrayList<>()).add(counts.ratio);
        }
        var strata = new HashMap<String, Stratum>();
        byLabel.forEach((name, ratios) -> strata.put(name, Stratum.summarize(ratios)));
        var keys = new ArrayList<>(results.keySet());
        keys.sort(Comparator.comparingInt((Key k) -> Integer.parseInt(k.peak.chrom.substring(3)))
                .thenComparingInt(k -> -k.peak.start).thenComparingInt(k -> k.peak.end)
                .thenComparing(Key::tumor));
        int retained = 0, incomplete = 0;
        try (var out = output(dir, "peaks.tsv", "Descriptor", "chrom", "start", "end", "tumor_id",
                "mutations", "meanCN", "cutoff", "pre", "post", "paper_pre", "paper_post",
                "paper_unclassified", "v3_1", "pre_clocklike", "post_clocklike", "ratio",
                "n", "q10", "q90", "retained", "status")) {
            for (Key key : keys) {
                Peak p = key.peak;
                Counts c = results.get(key);
                String descriptor = labels.get(p);
                Stratum s = strata.get(descriptor);
                String status = s == null ? "NO_DESCRIPTOR" : s.status(c.ratio);
                String keep = switch (status) {
                    case "RETAINED" -> "1";
                    case "N_LE_30", "OUTSIDE_QUANTILES" -> "0";
                    default -> "NA";
                };
                if (keep.equals("1")) retained++;
                if (status.equals("INCOMPLETE_RATIOS")) incomplete++;
                out.printRecord(descriptor == null ? "NA" : descriptor, p.chrom, p.start, p.end, key.tumor,
                        c.mutations, c.meanCN, c.cutoff, c.pre, c.post, c.pre, c.paperPost, c.unclassified,
                        value(c.percent), value(c.preClock), value(c.postClock), value(c.ratio),
                        s == null ? "NA" : s.n, s == null ? "NA" : value(s.low),
                        s == null ? "NA" : value(s.high), keep, status);
            }
        }
        source.check();
        for (Pin pin : auxiliary.values()) pin.check();
        meta.put("mutation_rows", rows);
        meta.put("centromere_excluded_rows", excluded);
        meta.put("peak_tumor_groups", groups.size());
        meta.put("paper_unclassified", unclassified);
        meta.put("missing_signatures", missing);
        meta.put("zero_signatures", zero);
        meta.put("unmatched_descriptors", unlabelled);
        meta.put("incomplete_ratio_groups", incomplete);
        meta.put("retained_groups", retained);
        warnings.add("Weights use SBS1 alone as in the script. The Methods also mention SBS5. "
                + "A shared positive weight changes the counts and cancels from the ratio.");
        warnings.add("Keep peaks.tsv private. P042 Figure 5A starts with annotated mutation rows."
                + " No Sequenza fitting, GISTIC peak calling or survival analysis was run.");
        if (masks.isEmpty()) warnings.add("No centromere exclusions applied. Supply --centromeres for the same genome build.");
        if (missing + zero > 0) warnings.add("Undefined ratios for " + missing + " missing and " + zero
                + " zero SBS1 percentages. Check --signatures tumor_id and v3_1. No values were imputed.");
        if (unlabelled > 0) warnings.add("No descriptor for " + unlabelled
                + " groups. Supply --descriptors with matching chrom, start and end for recurrence filtering.");
        if (incomplete > 0) warnings.add("Quantile selection unavailable for " + incomplete
                + " groups. Resolve all missing ratios within each affected descriptor.");
        if (unclassified > 0) warnings.add("The script counts " + unclassified
                + " mutations as post that the paper leaves unclassified. Inspect paper_unclassified.");
        if (groups.isEmpty()) warnings.add("NO_RESULT. Check mutation rows and centromere exclusions.");
        else if (retained == 0) warnings.add("No groups selected. Review status, descriptor sizes and strict quantile bounds.");
    }
}
