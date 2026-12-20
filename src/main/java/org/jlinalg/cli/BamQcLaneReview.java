/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** Apply R047 Supplementary Table 24 to a dense BamQC summary before lane merging. */
final class BamQcLaneReview {
    private BamQcLaneReview() {}

    record Decision(String sample, String lane, String status, String flags) {}
    private record Lane(String sample, String lane) {}

    private static final String DECISIONS = "sample_id\tlane\tstatus\tflags\tunavailable_count"
            + "\tfailure_flags\tjoint_calling_flags\tstrict_flags\n";
    private static final String DETAILS = "sample_id\tlane\tmetric\tobserved\tmin\tmax\tcode\tresult\n";
    private static final List<String> LABELS = List.of(
            "SAMPLE_ID", "LANE", "FAILURE_FLAGS", "JOINT_CALLING_FLAGS", "STRICT_FLAGS");
    private static final Set<String> MISSING = Set.of("", ".", "NA", "N/A", "NULL", "NAN", "+NAN", "-NAN");
    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private record Metric(String name, String min, String max, String code, BigDecimal low, BigDecimal high) {
        Metric(String name) { this(name, "", "", "", null, null); }
        Metric(String name, String min, String max, String code) {
            this(name, min, max, code, new BigDecimal(min), new BigDecimal(max));
        }

        String evaluate(String value, long line) throws IOException {
            if (name.equals("READ_LENGTH") && value.equals("variable")) return null;
            if (MISSING.contains(value.toUpperCase(Locale.ROOT))) return low == null ? null : "UNAVAILABLE";
            if (DECIMAL.matcher(value).matches()) {
                try {
                    BigDecimal x = new BigDecimal(value);
                    if (low == null) return null;
                    return x.compareTo(low) < 0 || x.compareTo(high) > 0 ? "FLAG" : "PASS";
                } catch (NumberFormatException ignored) {
                    // An exponent outside BigDecimal's range is also an invalid measurement.
                }
            }
            throw new IOException("Invalid " + name + " on BamQC line " + line + ". Supply a decimal or NA.");
        }
    }

    // UK Biobank WGS, doi:10.1038/s41586-025-09272-9, Supplementary Table 24.
    // Keep the printed limits and case, including I for NZ_INSERTIONS and o for FF_RR_PAIRS.
    // Metrics without bounds still occur in the input but do not enter the decision.
    private static final List<Metric> METRICS = List.of(
            new Metric("TOTAL_BPS", "3e8", "1e14", "C"),
            new Metric("TOTAL_READ_PAIRS"),
            new Metric("READ_LENGTH"),
            new Metric("MEAN_BASE_QUAL_PER_READ", "30", "100", "Q"),
            new Metric("STD_BASE_QUAL_PER_READ", "-1", "10", "Q"),
            new Metric("MEAN_N_COUNT_PER_READ", "-1", "10", "N"),
            new Metric("STD_N_COUNT_PER_READ", "-1", "30", "N"),
            new Metric("MEAN_GC_CONTENT_PER_READ", "39", "45", "G"),
            new Metric("STD_GC_CONTENT_PER_READ", "-1", "15", "G"),
            new Metric("MEAN_BASE_QUAL_PER_POSITION", "30", "100", "Q"),
            new Metric("STD_BASE_QUAL_PER_POSITION", "-1", "6", "Q"),
            new Metric("MEAN_N_PER_POSITION", "-1", "10", "N"),
            new Metric("STD_N_PER_POSITION", "-1", "10", "N"),
            new Metric("MEAN_A_PER_POSITION", "25", "35", "B"),
            new Metric("STD_A_PER_POSITION", "-1", "10", "B"),
            new Metric("MEAN_C_PER_POSITION", "15.5", "25", "B"),
            new Metric("STD_C_PER_POSITION", "-1", "10", "B"),
            new Metric("MEAN_G_PER_POSITION", "17", "24", "B"),
            new Metric("STD_G_PER_POSITION", "-1", "10", "B"),
            new Metric("MEAN_T_PER_POSITION", "25", "33", "B"),
            new Metric("STD_T_PER_POSITION", "-1", "10", "B"),
            new Metric("32_MER_ERROR_RATE"),
            new Metric("ADAPTER_8_MERS", "-1", "5", "A"),
            new Metric("MARKED_DUPLICATE", "-1", "60", "D"),
            new Metric("UNMAPPED", "-1", "20", "U"),
            new Metric("BOTH_UNMAPPED", "-1", "30", "U"),
            new Metric("FIRST_UNMAPPED", "-1", "30", "U"),
            new Metric("SECOND_UNMAPPED", "-1", "30", "U"),
            new Metric("PROPER_PAIRS"),
            new Metric("PROPER_PAIRS_AUTOSOME", "95", "1000", "P"),
            new Metric("FF_RR_PAIRS", "-1", "0.1", "o"),
            new Metric("MEAN_COVERAGE", "0.1", "100000", "C"),
            new Metric("STD_COVERAGE", "-1", "100000", "C"),
            new Metric("MEAN_INSERT_SIZE", "-1", "10000", "I"),
            new Metric("STD_INSERT_SIZE"),
            new Metric("ADAPTER_INSERT_SIZE", "-1", "20", "A"),
            new Metric("MAPPING_QUAL_60"),
            new Metric("MAPPING_QUAL_40"),
            new Metric("MAPPING_QUAL_20"),
            new Metric("MEAN_MISMATCHES", "-1", "5", "m"),
            new Metric("MEAN_DELETIONS"),
            new Metric("MEAN_INSERTIONS"),
            new Metric("NZ_DELETIONS", "-1", "0.1", "d"),
            new Metric("NZ_INSERTIONS", "-1", "0.1", "I"),
            new Metric("CLIPPED_5_PRIME", "-1", "6", "c"),
            new Metric("CLIPPED_3_PRIME", "-1", "30", "c"),
            new Metric("C>A", "0.3", "0.7", "O"),
            new Metric("G>A", "0.4", "0.6", "O"),
            new Metric("T>A", "0.3", "0.7", "O"),
            new Metric("A>C", "0.3", "0.7", "O"),
            new Metric("G>C", "0.3", "0.7", "O"),
            new Metric("T>C", "0.3", "0.7", "O"));

    static List<Decision> review(Path summary, Path decisions, Path details, List<String> warnings) throws IOException {
        boolean newDecisions = false, newDetails = false;
        try (var input = Files.newBufferedReader(summary)) {
            Map<String, Integer> header = header(input.readLine());
            try (var lanes = Files.newBufferedWriter(decisions, CREATE_NEW)) {
                newDecisions = true;
                try (var metrics = Files.newBufferedWriter(details, CREATE_NEW)) {
                    newDetails = true;
                    return assess(input, header, lanes, metrics, warnings);
                }
            }
        } catch (IOException | RuntimeException error) {
            if (newDecisions) discard(decisions, error);
            if (newDetails) discard(details, error);
            throw error;
        }
    }

    private static void discard(Path output, Exception error) {
        try {
            Files.deleteIfExists(output);
        } catch (IOException failure) {
            error.addSuppressed(failure);
        }
    }

    private static String[] fields(String row, long line) throws IOException {
        String[] parts = row.split("\t", -1);
        if (parts.length != LABELS.size() + METRICS.size())
            throw new IOException("Expected 57 tab-separated BamQC fields on line " + line + ".");
        for (int i = 0; i < parts.length; i++) {
            if (parts[i].chars().anyMatch(Character::isISOControl))
                throw new IOException("Control character on BamQC line " + line + ".");
            parts[i] = parts[i].strip();
        }
        return parts;
    }

    private static Map<String, Integer> header(String line) throws IOException {
        if (line == null) throw new IOException("Supply the BamQC dense summary with its column header.");
        String[] titles = fields(line, 1);
        Map<String, Integer> positions = new HashMap<>();
        for (int i = 0; i < titles.length; i++)
            if (positions.put(titles[i], i) != null) throw new IOException("Duplicate BamQC summary column.");
        for (String name : LABELS)
            if (!positions.containsKey(name)) throw new IOException("Missing BamQC column " + name);
        for (Metric metric : METRICS)
            if (!positions.containsKey(metric.name)) throw new IOException("Missing BamQC column " + metric.name);
        return positions;
    }

    private static List<Decision> assess(BufferedReader input, Map<String, Integer> header,
                                         BufferedWriter lanes, BufferedWriter metrics,
                                         List<String> warnings) throws IOException {
        lanes.write(DECISIONS);
        metrics.write(DETAILS);
        List<Decision> result = new ArrayList<>();
        Set<Lane> seen = new HashSet<>();
        long line = 1, excluded = 0, incomplete = 0;
        for (String row; (row = input.readLine()) != null;) {
            String[] values = fields(row, ++line);
            String sample = values[header.get("SAMPLE_ID")], lane = values[header.get("LANE")];
            if (sample.isEmpty() || lane.isEmpty())
                throw new IOException("Missing SAMPLE_ID or LANE on BamQC line " + line + ".");
            if (!seen.add(new Lane(sample, lane)))
                throw new IOException("Duplicate SAMPLE_ID and LANE on BamQC line " + line + ".");

            int unavailable = 0;
            StringBuilder codes = new StringBuilder();
            for (Metric metric : METRICS) {
                String observed = values[header.get(metric.name)];
                String outcome = metric.evaluate(observed, line);
                if (outcome == null) continue;
                if (outcome.equals("FLAG") && codes.indexOf(metric.code) < 0) codes.append(metric.code);
                if (outcome.equals("UNAVAILABLE")) unavailable++;
                metrics.write(String.join("\t", sample, lane, metric.name, observed,
                        metric.min, metric.max, metric.code, outcome) + "\n");
            }
            String flags = codes.isEmpty() ? "-" : codes.toString();
            String status = !codes.isEmpty() ? "EXCLUDE" : unavailable > 0 ? "REVIEW" : "PASS";
            if (!codes.isEmpty()) excluded++;
            if (unavailable > 0) incomplete++;
            result.add(new Decision(sample, lane, status, flags));
            lanes.write(String.join("\t", sample, lane, status, flags, Integer.toString(unavailable),
                    values[header.get("FAILURE_FLAGS")], values[header.get("JOINT_CALLING_FLAGS")],
                    values[header.get("STRICT_FLAGS")]) + "\n");
        }
        if (result.isEmpty()) warnings.add("NO_RESULT. No lane rows. Check the dense BamQC summary.");
        if (excluded > 0) warnings.add("EXCLUDE. " + excluded
                + " lanes violate Table S24 limits. Check flagged metrics before merging.");
        if (incomplete > 0) warnings.add("UNAVAILABLE. " + incomplete
                + " lanes lack required measurements. Resolve missing values before accepting any REVIEW lane.");
        return List.copyOf(result);
    }
}
