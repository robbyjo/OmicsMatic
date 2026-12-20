/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringJoiner;
import java.util.regex.Pattern;

import static org.jlinalg.cli.DestructReviewInputs.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.FollowupSupport.row;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** P011 make_figures.py:165-193. Keep shared predictions and the two distinct source orderings. */
final class PandasBreakpoints {
    private PandasBreakpoints() {}

    private static final Pattern CHROMOSOME = Pattern.compile("(?:[1-9]|1[0-9]|2[0-2]|X|Y)");
    private static final Pattern AMPLICON = Pattern.compile("([0-9]+):([0-9]+)-([0-9]+)");
    // pandas 2.1.4 read_csv default null markers, in addition to blanks and NA handled by readCells.
    private static final Set<String> NULLS = Set.of("#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN",
            "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NULL", "NaN", "None", "n/a", "nan", "null");

    static void calculate(Map<String,String> options, Path dir, Map<String,Object> manifest,
                          List<String> warnings) throws Exception {
        var calls = calls(Path.of(required(options, "breakpoints")));
        int original = calls.byId().size();
        calls.byId().values().removeIf(c -> !CHROMOSOME.matcher(c.a).matches() || !CHROMOSOME.matcher(c.b).matches());
        Map<String,String> roster = populations(null, true);
        // The shared reader deduplicates globally BEFORE looking up the retained prediction IDs.
        var audit = readCells(Path.of(required(options, "read-cells")), calls, roster);
        for (var entry : calls.byId().entrySet()) {
            if (entry.getValue().perLibrary.isEmpty()) {
                // The authors convert every aligned samples value to a tuple. An unmatched ID has no tuple.
                throw new IOException("Canonical prediction " + entry.getKey()
                        + " has no support after global comment deduplication. Supply matching joint tables.");
            }
        }
        Map<String,Set<Interval>> bins = options.containsKey("bins")
                ? amplicons(Path.of(required(options, "bins"))) : null;
        Map<String,Repeats> repeats = options.containsKey("ta-repeats")
                ? repeats(Path.of(required(options, "ta-repeats"))) : null;
        if (bins == null) warnings.add("in_amplicon is NA. Supply --bins 10kb_bin_info.csv for breakpoint membership.");
        if (repeats == null) warnings.add("ta_repeats is NA. Supply --ta-repeats TA_repeats_hg19.bed for overlap lengths.");
        if (calls.byId().isEmpty()) warnings.add("No canonical P011 breakpoints. Check both chromosome fields for 1-22, X or Y.");
        if (audit.get("unmatched_first_occurrences") != 0)
            warnings.add(audit.get("unmatched_first_occurrences") + " first read comments had no canonical prediction.");
        manifest.put("input_predictions", original);
        manifest.put("canonical_predictions", calls.byId().size());
        manifest.put("cell_read_join", audit);
        manifest.put("support_rows", writeSupport(dir, calls, roster, bins, repeats));
        manifest.put("predictions_by_condition_count", writePredictions(dir, calls, roster));
    }

    private static long writeSupport(Path dir, Calls calls, Map<String,String> roster,
                                     Map<String,Set<Interval>> bins, Map<String,Repeats> repeats) throws IOException {
        var ids = new ArrayList<>(calls.byId().keySet());
        ids.sort(null);
        int type = calls.header().indexOf("type");
        long rows = 0;
        try (var out = Files.newBufferedWriter(dir.resolve("support.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write("library\tprediction_id\tn_reads\tn_cells\ttype\tspan\tin_amplicon\tta_repeats\tnum_reads\tbrief_condition\n");
            for (String library : roster.keySet().stream().sorted().toList()) {
                for (Long id : ids) {
                    Call c = calls.byId().get(id);
                    Counts counts = c.perLibrary.get(library);
                    if (counts == null) continue;
                    counts.cells.removeIf(NULLS::contains);
                    long lo = Math.min(c.posA, c.posB), hi = Math.max(c.posA, c.posB);
                    String span = c.a.equals(c.b) ? Long.toString(hi - lo) : "NA";
                    String amp = "NA", ta = "NA";
                    if (bins != null) amp = contains(bins, c.a, c.posA) || contains(bins, c.b, c.posB)
                            ? "True" : "False";
                    if (repeats != null) {
                        Repeats index = repeats.get(c.a);
                        ta = c.a.equals(c.b) && index != null ? Long.toString(index.overlap(lo, hi)) : "0";
                    }
                    row(out, new String[]{library, id.toString(), Long.toString(counts.reads),
                            Integer.toString(counts.cells.size()), c.row.get(type), span, amp, ta,
                            Long.toString(c.reads), roster.get(library)});
                    rows++;
                }
            }
        }
        return rows;
    }

    private static Map<Integer,Long> writePredictions(Path dir, Calls calls, Map<String,String> roster) throws IOException {
        Map<Integer,Long> histogram = new java.util.TreeMap<>();
        var libraries = roster.keySet().stream().sorted().toList();
        try (var out = Files.newBufferedWriter(dir.resolve("predictions.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write("prediction_id\tsamples\tn_samples\tlabel\n");
            for (var entry : calls.byId().entrySet()) {
                var support = entry.getValue().perLibrary;
                var samples = new StringJoiner(",");
                var label = new StringJoiner(",");
                // groupby sorts library keys; unique() retains that first appearance order.
                for (String library : libraries) if (support.containsKey(library)) samples.add(roster.get(library));
                // The shorter display label instead follows the explicit paper order.
                for (var item : roster.entrySet()) {
                    if (support.containsKey(item.getKey())) {
                        String condition = item.getValue();
                        label.add(condition.substring(condition.lastIndexOf('_') + 1));
                    }
                }
                row(out, new String[]{entry.getKey().toString(), samples.toString(), Integer.toString(support.size()),
                        label.toString()});
                histogram.merge(support.size(), 1L, Long::sum);
            }
        }
        return histogram;
    }

    private record Interval(long start, long end) {
        Interval {
            if (start < 0 || end < start) throw new IllegalArgumentException("Invalid interval " + start + ".." + end);
        }
    }

    private static Map<String,Set<Interval>> amplicons(Path file) throws IOException {
        Map<String,Set<Interval>> result = new HashMap<>();
        try (var table = new Table(file)) {
            table.require("amplicon_id");
            for (var record : table.parser) {
                check(record);
                var match = AMPLICON.matcher(text(record, "amplicon_id"));
                if (!match.matches()) throw new IOException("Invalid amplicon_id at bin " + record.getRecordNumber());
                String chr = Integer.toString(Integer.parseInt(match.group(1)));
                result.computeIfAbsent(chr, k -> new HashSet<>())
                        .add(new Interval(Long.parseLong(match.group(2)), Long.parseLong(match.group(3))));
            }
        }
        if (result.isEmpty()) throw new IOException("No amplicon_id values in --bins");
        return result;
    }

    private static boolean contains(Map<String,Set<Interval>> bins, String chromosome, long position) {
        for (Interval i : bins.getOrDefault(chromosome, Set.of()))
            if (i.start <= position && position <= i.end) return true;
        return false;
    }

    /** Integral of the number of interval endpoints passed, using sorted coordinates and prefix sums. */
    private static final class Endpoints {
        private final long[] points, sums;
        Endpoints(long[] points) {
            this.points = points;
            Arrays.sort(points);
            sums = new long[points.length + 1];
            for (int i = 0; i < points.length; i++) sums[i + 1] = Math.addExact(sums[i], points[i]);
        }
        long integral(long x) {
            int lo = 0, hi = points.length;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (points[mid] < x) lo = mid + 1;
                else hi = mid;
            }
            return Math.subtractExact(Math.multiplyExact(x, lo), sums[lo]);
        }
    }

    // Sum each clipped intersection separately, including overlaps between distinct BED rows.
    private record Repeats(Endpoints starts, Endpoints ends) {
        long overlap(long lo, long hi) {
            return (starts.integral(hi) - ends.integral(hi)) - (starts.integral(lo) - ends.integral(lo));
        }
    }

    private static Map<String,Repeats> repeats(Path path) throws IOException {
        Map<String,List<Interval>> intervals = new HashMap<>();
        try (var reader = textReader(path)) {
            int line = 0;
            for (String s; (s = reader.readLine()) != null;) {
                line++;
                if (s.isBlank()) continue;
                String[] fields = s.split("\t", 4);
                if (fields.length < 3 || !fields[0].startsWith("chr") || fields[0].length() <= 3)
                    throw new IOException("Expected chr-prefixed hg19 BED at line " + line);
                var region = new Interval(Long.parseLong(fields[1]), Long.parseLong(fields[2]));
                intervals.computeIfAbsent(fields[0].substring(3), k -> new ArrayList<>()).add(region);
            }
        }
        if (intervals.isEmpty()) throw new IOException("No intervals in --ta-repeats");
        Map<String,Repeats> result = new HashMap<>();
        intervals.forEach((chr, list) -> result.put(chr, new Repeats(
                new Endpoints(list.stream().mapToLong(Interval::start).toArray()),
                new Endpoints(list.stream().mapToLong(Interval::end).toArray()))));
        return result;
    }
}
