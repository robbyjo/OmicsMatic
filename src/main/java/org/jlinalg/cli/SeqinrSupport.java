/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;

/** Transcript support from supplied per-junction counts, evaluated separately for each cohort. */
final class SeqinrSupport {
    private static final String INPUT = "cohort\tgene\ttranscript\tjunction\treads";
    private static final String OUTPUT = "cohort\tgene\ttranscript\tn\tmedian\tcovered\tfraction\tsupported\tstrict_supported\n";
    private static final int MAX_LINE = 65_536;

    private SeqinrSupport() { }

    private record Key(String cohort, String transcript) { }

    private static final class Group {
        final String gene;
        final Map<Integer,Integer> readings = new HashMap<>();
        int last, covered;

        Group(String gene) { this.gene = gene; }

        String median() {
            int[] sorted = readings.values().stream().mapToInt(Integer::intValue).sorted().toArray();
            int n = sorted.length;
            long sum = (long) sorted[(n - 1) / 2] + sorted[n / 2];
            return Long.toString(sum / 2) + (sum % 2 == 0 ? "" : ".5");
        }
    }

    static Map<String,Long> summarize(Path input, Path output, List<String> warnings) throws IOException {
        var groups = new LinkedHashMap<Key,Group>();
        long junctions = 0, zeroReads = 0;
        try (var raw = new BufferedInputStream(Files.newInputStream(input));
             var decoded = decode(raw);
             var reader = new BufferedReader(new InputStreamReader(decoded, StandardCharsets.UTF_8.newDecoder()))) {
            if (!INPUT.equals(line(reader, 1))) throw new IOException("Expected exact TSV header " + INPUT);
            String row;
            while ((row = line(reader, junctions + 2)) != null) {
                long number = junctions + 2;
                String[] fields = row.split("\t", -1);
                if (fields.length != 5) throw error(number, "expected five tab-separated fields");
                for (int i = 0; i < 3; i++) {
                    String id = fields[i];
                    if (id.isBlank() || !id.equals(id.strip()) || id.equals(".") || id.equals("NA")
                            || id.chars().anyMatch(Character::isISOControl)) {
                        throw error(number, "missing or malformed cohort, gene or transcript");
                    }
                }
                int ordinal = integer(fields[3], "junction", number);
                if (ordinal == 0) throw error(number, "junction ordinals must start at 1");
                int reads = integer(fields[4], "reads", number);
                var key = new Key(fields[0], fields[2]);
                Group group = groups.computeIfAbsent(key, ignored -> new Group(fields[1]));
                if (!fields[1].equals(group.gene)) throw error(number, "inconsistent gene for " + key);
                if (group.readings.putIfAbsent(ordinal, reads) != null) {
                    throw error(number, "duplicate junction " + ordinal + " for " + key);
                }
                group.last = Math.max(group.last, ordinal);
                if (reads >= 8) group.covered++;
                if (reads == 0) zeroReads++;
                junctions++;
            }
        }

        // Unique positive ordinals are contiguous from 1 iff their maximum equals their count.
        for (var entry : groups.entrySet()) {
            Group group = entry.getValue();
            if (group.last != group.readings.size()) {
                throw new IOException("Missing junction ordinal for " + entry.getKey()
                        + ". Supply every junction from 1 to " + group.last + ", including zero reads.");
            }
        }
        long supported = 0, strictSupported = 0;
        try (var writer = Files.newBufferedWriter(output.resolve("support.tsv"), StandardCharsets.UTF_8,
                StandardOpenOption.CREATE_NEW)) {
            writer.write(OUTPUT);
            for (var entry : groups.entrySet()) {
                Key key = entry.getKey();
                Group group = entry.getValue();
                int n = group.readings.size();
                long difference = 4L * group.covered - 3L * n;
                if (difference >= 0) supported++;
                if (difference > 0) strictSupported++;
                writer.write(String.join("\t", key.cohort(), group.gene, key.transcript(),
                        Integer.toString(n), group.median(), Integer.toString(group.covered),
                        Double.toString((double) group.covered / n), difference >= 0 ? "Yes" : "No",
                        difference > 0 ? "Yes" : "No"));
                writer.write('\n');
            }
        }
        long boundary = supported - strictSupported;
        if (boundary > 0) warnings.add(boundary + " cohort/transcript group(s) at the exact 75% boundary. "
                + "These meet the inclusive threshold (supported) and fail the strict threshold (strict_supported).");
        warnings.add("Unreported trailing junctions cannot be detected from the supplied counts. "
                + "Check that each transcript includes all junctions, including those with zero reads.");
        return Map.of("groups", (long) groups.size(), "junctions", junctions, "supported", supported,
                "strict_supported", strictSupported, "boundary", boundary, "zero_reads", zeroReads);
    }

    private static InputStream decode(BufferedInputStream raw) throws IOException {
        raw.mark(2);
        boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
        raw.reset();
        return gzip ? GzipCompressorInputStream.builder().setInputStream(raw)
                .setDecompressConcatenated(true).get() : raw;
    }

    private static String line(BufferedReader reader, long number) throws IOException {
        var value = new StringBuilder();
        for (;;) {
            int ch = reader.read();
            if (ch == -1) return value.isEmpty() ? null : value.toString();
            if (ch == '\n') return value.toString();
            if (ch == '\r') {
                if (reader.read() != '\n') throw error(number, "expected LF or CRLF line endings");
                return value.toString();
            }
            if (value.length() >= MAX_LINE) throw error(number, "row exceeds " + MAX_LINE + " characters");
            value.append((char) ch);
        }
    }

    private static int integer(String field, String name, long number) throws IOException {
        if (field.isEmpty()) throw error(number, "missing " + name);
        int result = 0;
        for (int i = 0; i < field.length(); i++) {
            int digit = field.charAt(i) - '0';
            if (digit < 0 || digit > 9 || result > (Integer.MAX_VALUE - digit) / 10) {
                throw error(number, "expected a decimal integer in 0..2147483647 for " + name);
            }
            result = result * 10 + digit;
        }
        return result;
    }

    private static IOException error(long number, String message) {
        return new IOException("TSV line " + number + " " + message);
    }
}
