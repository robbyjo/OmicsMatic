/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;

/** Audit deposited ChIP_Zwart narrowPeak fragments without reconstructing pre-subtraction peaks. */
final class ChipZwartPeaks {
    private ChipZwartPeaks() {}

    private static final BigDecimal TWO = BigDecimal.valueOf(2);
    private static final BigDecimal THREE = BigDecimal.valueOf(3);
    private static final BigDecimal UNKNOWN = BigDecimal.valueOf(-1);
    private static final List<String> COLUMNS = List.of("rows", "sum_bp", "union_bp",
            "logq_gt_2", "logq_gt_3", "logq_eq_2", "logq_eq_3", "logq_unknown",
            "summit_unknown", "summit_out_of_bounds", "repeated_names", "score_gt_1000");

    private record Span(long start, long end) {}

    private static final class Sample {
        final Map<String, List<Span>> spans = new HashMap<>();
        final HashSet<String> names = new HashSet<>();
        long rows, sumBp, aboveTwo, aboveThree, equalTwo, equalThree, noQ;
        long noSummit, outside, repeats, highScores;

        void add(String[] f) throws IOException {
            if (f.length != 10) throw new IOException("Expected 10 tab-separated narrowPeak fields");
            if (f[0].isEmpty() || f[0].chars().anyMatch(Character::isWhitespace))
                throw new IOException("Invalid chromosome or contig identifier");
            long start = integer(f[1], "chromStart"), end = integer(f[2], "chromEnd");
            if (start >= end) throw new IOException("Require 0 <= chromStart < chromEnd");
            if (f[3].isBlank() || !f[3].equals(f[3].strip()))
                throw new IOException("Supply a name or '.'");
            if (integer(f[4], "score") > 1000) highScores++;
            if (!f[5].equals(".") && !f[5].equals("+") && !f[5].equals("-"))
                throw new IOException("Expected strand +, - or .");
            decimal(f[6], "signalValue", false);
            decimal(f[7], "pValue", true);
            BigDecimal q = decimal(f[8], "qValue", true);
            if (q.signum() < 0) noQ++;
            else {
                int two = q.compareTo(TWO), three = q.compareTo(THREE);
                if (two > 0) aboveTwo++;
                if (three > 0) aboveThree++;
                if (two == 0) equalTwo++;
                if (three == 0) equalThree++;
            }
            if (f[9].equals("-1")) noSummit++;
            else if (integer(f[9], "summit offset") >= end - start) outside++;

            // A blacklist subtraction can emit two rows carrying the original name and summit.
            if (!f[3].equals(".") && !names.add(f[3])) repeats++;
            spans.computeIfAbsent(f[0], k -> new ArrayList<>()).add(new Span(start, end));
            sumBp = Math.addExact(sumBp, end - start);
            rows++;
        }

        private long union() {
            long total = 0;
            for (var intervals : spans.values()) {
                intervals.sort(Comparator.comparingLong(Span::start));
                long right = 0;
                for (var span : intervals) {
                    if (span.end > right) {
                        total = Math.addExact(total, span.end - Math.max(right, span.start));
                        right = span.end;
                    }
                }
            }
            return total;
        }

        long[] values() {
            return new long[]{rows, sumBp, union(), aboveTwo, aboveThree, equalTwo, equalThree,
                    noQ, noSummit, outside, repeats, highScores};
        }
    }

    private static long integer(String token, String field) throws IOException {
        try {
            if (token.isEmpty() || !token.chars().allMatch(c -> c >= '0' && c <= '9'))
                throw new NumberFormatException();
            return Long.parseLong(token);
        } catch (NumberFormatException e) {
            throw new IOException("Expected a nonnegative integer for " + field, e);
        }
    }

    private static BigDecimal decimal(String token, String field, boolean allowUnknown) throws IOException {
        try {
            BigDecimal value = new BigDecimal(token);
            if (value.signum() >= 0 || allowUnknown && value.compareTo(UNKNOWN) == 0) return value;
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a finite decimal for " + field, ex);
        }
        throw new IOException("Expected nonnegative " + field + (allowUnknown ? " or -1 for unknown" : ""));
    }

    private static long[] read(Path path) throws IOException {
        var sample = new Sample();
        long line = 0;
        try (var in = new BufferedInputStream(Files.newInputStream(path));
             var data = path.getFileName().toString().endsWith(".gz") ? new GZIPInputStream(in) : in;
             var reader = new BufferedReader(new InputStreamReader(data, StandardCharsets.UTF_8.newDecoder()))) {
            String row;
            while ((row = reader.readLine()) != null) {
                line++;
                if (line == 1 && row.startsWith("\uFEFF")) row = row.substring(1);
                if (row.indexOf('\t') < 0 && (row.startsWith("track ") || row.startsWith("browser ")
                        || row.startsWith("#") || row.isBlank())) continue;
                sample.add(row.split("\t", -1));
            }
        } catch (java.nio.file.FileSystemException ex) {
            throw ex;
        } catch (IOException | ArithmeticException ex) {
            throw new IOException(path.getFileName() + " at line " + line + ". " + ex.getMessage(), ex);
        }
        return sample.values();
    }

    private static boolean supported(Path path) {
        String name = path.getFileName().toString();
        return name.endsWith(".narrowPeak") || name.endsWith(".narrowPeak.gz");
    }

    static Map<String,Long> run(Path directory, Path stage, List<String> warnings) throws IOException {
        List<Path> inputs;
        try (var files = Files.list(directory)) {
            inputs = files.filter(ChipZwartPeaks::supported)
                    .sorted(Comparator.comparing(p -> p.getFileName().toString())).toList();
        }
        if (inputs.isEmpty()) throw new NoSuchFileException("Supply .narrowPeak or .narrowPeak.gz files in " + directory);
        var totals = new LinkedHashMap<String,Long>();
        totals.put("files", (long) inputs.size());
        for (String field : COLUMNS) totals.put(field, 0L);
        Path pending = Files.createTempFile(stage, ".peaks-", ".tmp");
        try {
            try (var writer = Files.newBufferedWriter(pending, StandardCharsets.UTF_8)) {
                writer.write("file\t" + String.join("\t", COLUMNS) + "\n");
                for (Path path : inputs) {
                    String name = path.getFileName().toString();
                    if (!Files.isRegularFile(path) || !Files.isReadable(path))
                        throw new NoSuchFileException("Supply a readable narrowPeak file at " + path);
                    if (name.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Remove control characters from narrowPeak filenames");
                    long[] values = read(path);
                    if (values[0] == 0) warnings.add("WARNING. No peaks in " + name + ". Check the upstream log.");
                    String[] row = new String[1 + values.length];
                    row[0] = name;
                    for (int i = 0; i < values.length; i++) {
                        row[i + 1] = Long.toString(values[i]);
                        totals.merge(COLUMNS.get(i), values[i], Math::addExact);
                    }
                    FollowupSupport.row(writer, row);
                }
            }
            Files.move(pending, stage.resolve("peaks.tsv"));
        } catch (ArithmeticException ex) {
            throw new IOException("Total peak widths exceed the signed 64-bit range", ex);
        } finally {
            Files.deleteIfExists(pending);
        }
        warnings.add("WARNING. P020 Methods require q < 0.01 and GEO reports q < 0.001. Compare logq_gt_2 and "
                + "logq_gt_3 on the reported -log10(q) values. Ties and unknowns are counted separately.");
        warnings.add("WARNING. Count supplied rows, including post-blacklist fragments. Subtraction can split or "
                + "trim peaks and leave inherited names and summit offsets, even when an offset still fits. "
                + "Check original calls before using summits. No rows were merged by name. The union_bp total "
                + "sums per-file unions using exact chromosome names, independent of strand.");
        if (totals.get("summit_out_of_bounds") > 0)
            warnings.add("WARNING. Summit offsets outside their intervals were counted without correction.");
        if (totals.get("score_gt_1000") > 0)
            warnings.add("WARNING. MACS scores exceed the browser display range of 0–1000. "
                    + "They were counted without clipping. Use column 9 for -log10(q).");
        return totals;
    }
}
