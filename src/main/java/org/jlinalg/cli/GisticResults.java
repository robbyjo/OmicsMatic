/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.Closeable;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Reads the public GISTIC result formats. Coordinates and reported numeric spellings are retained. */
final class GisticResults {
    private static final Set<String> UNDEFINED = Set.of("NA", "NaN", "Inf", "+Inf", "-Inf", "Infinity", "-Infinity");
    private GisticResults() {}

    static Map<String, Long> write(Path lesions, Path ampGenes, Path delGenes, Path scores, Path broad,
                                   Path outDir) throws IOException {
        if (lesions == null && ampGenes == null && delGenes == null && scores == null && broad == null)
            throw new IOException("Supply at least one GISTIC result table.");
        Map<String, Long> counts = new LinkedHashMap<>();
        var index = new GisticPeaks();
        if (lesions != null) index.readLesions(lesions, outDir, counts);
        if (ampGenes != null || delGenes != null)
            index.readGenes(ampGenes, delGenes, lesions != null, outDir, counts);
        if (scores != null) readScores(scores, outDir, counts);
        if (broad != null) readArms(broad, outDir, counts);
        return counts;
    }

    static final class Input implements Closeable {
        private final Path file;
        private final BufferedReader reader;
        private long line;

        Input(Path file) throws IOException {
            this.file = file;
            reader = FollowupSupport.textReader(file);
        }

        String[] next() throws IOException {
            for (String text; (text = reader.readLine()) != null;) {
                line++;
                if (line == 1 && text.startsWith("\uFEFF")) text = text.substring(1);
                if (text.isEmpty()) continue;
                return text.split("\t", -1);
            }
            return null;
        }

        String[] required() throws IOException {
            String[] row = next();
            if (row == null) throw error("Expected another table row.");
            return row;
        }

        IOException error(String message) {
            return new IOException(file.getFileName() + " line " + line + ": " + message);
        }

        @Override public void close() throws IOException { reader.close(); }
    }

    static final class Output implements Closeable {
        private final BufferedWriter writer;
        private final String name;
        private final Map<String, Long> counts;
        private long rows;

        Output(Path directory, String name, Map<String, Long> counts, String header) throws IOException {
            this.name = name;
            this.counts = counts;
            writer = Files.newBufferedWriter(directory.resolve(name), StandardOpenOption.CREATE_NEW);
            try {
                writer.write(header);
                writer.write('\n');
            } catch (IOException e) {
                writer.close();
                throw e;
            }
        }

        void row(String... values) throws IOException {
            FollowupSupport.row(writer, values);
            rows++;
        }

        @Override public void close() throws IOException {
            writer.close();
            counts.put(name, rows);
        }
    }

    static String label(String text) {
        return text.strip().toLowerCase(Locale.ROOT).replace('_', ' ');
    }

    static void width(Input in, String[] row, int n) throws IOException {
        if (row.length < n) throw in.error("Expected " + n + " fields, found " + row.length + ".");
        for (int i = n; i < row.length; i++)
            if (!row[i].isEmpty()) throw in.error("Unexpected data after field " + n + ".");
    }

    static int lastField(String[] row) {
        int n = row.length;
        while (n > 0 && row[n - 1].isEmpty()) n--;
        return n;
    }

    static String direction(Input in, String text) throws IOException {
        return switch (label(text)) {
            case "amp", "amplification" -> "AMP";
            case "del", "deletion" -> "DEL";
            default -> throw in.error("Unrecognized copy-number direction '" + text + "'.");
        };
    }

    static BigDecimal probability(Input in, String value) throws IOException {
        try {
            BigDecimal p = new BigDecimal(value.strip());
            if (p.signum() >= 0 && p.compareTo(BigDecimal.ONE) <= 0) return p;
        } catch (NumberFormatException ignored) {
            // Report the source table and line below, including for blank cells.
        }
        throw in.error("Expected a q-value between 0 and 1, found '" + value + "'.");
    }

    static long integer(Input in, String text) throws IOException {
        try {
            long value = Long.parseLong(text.strip());
            if (value >= 0) return value;
        } catch (NumberFormatException ignored) { }
        throw in.error("Expected a nonnegative integer, found '" + text + "'.");
    }

    static void numeric(Input in, String text, boolean allowUndefined) throws IOException {
        if (allowUndefined && UNDEFINED.contains(text)) return;
        try {
            if (Double.isFinite(Double.parseDouble(text))) return;
        } catch (NumberFormatException ignored) { }
        throw in.error("Expected a numeric value, found '" + text + "'.");
    }

    private static List<String> labels(String[] row) {
        return Arrays.stream(row, 0, lastField(row)).map(GisticResults::label).toList();
    }

    private static void readScores(Path source, Path dir, Map<String, Long> counts) throws IOException {
        try (var in = new Input(source);
             var out = new Output(dir, "scores.tsv", counts,
                     "direction\tchromosome\tstart\tend\tneg_log10_q\tg_score\taverage_amplitude\tfrequency\tposition_offset")) {
            String[] sourceHeader = in.required();
            var h = labels(sourceHeader);
            boolean points = h.size() == 8 && h.subList(0, 4).equals(List.of("type", "chromosome", "position", "position offset"))
                    && Set.of("qvalue(-log10)", "-log10(q-value)").contains(h.get(4))
                    && h.subList(5, 8).equals(List.of("g-score", "average amplitude", "frequency"));
            if (!points && !h.equals(List.of("type", "chromosome", "start", "end", "-log10(q-value)",
                    "g-score", "average amplitude", "frequency")))
                throw in.error("Expected original GISTIC interval scores or publisher Position/Position_offset scores.");
            try (var annotations = points ? new Output(dir, "score-annotations.tsv", counts,
                    "source_row\t" + String.join("\t", Arrays.copyOf(sourceHeader, 8))) : null) {
                long sourceRow = 0;
                for (String[] row; (row = in.next()) != null;) {
                    sourceRow++;
                    width(in, row, 8);
                    String type = label(row[0]);
                    if (points && (type.equals("chr") || type.equals("gene amp") || type.equals("gene del"))) {
                        annotations.row(Long.toString(sourceRow), row[0], row[1], row[2], row[3], row[4], row[5], row[6], row[7]);
                        continue;
                    }
                    String chr = row[1].strip(), start = row[2].strip(), fourth = row[3].strip();
                    if (chr.isEmpty()) throw in.error("Missing score chromosome.");
                    long first = integer(in, start);
                    if (points) numeric(in, fourth, false);
                    else if (integer(in, fourth) < first) throw in.error("Score interval ends before its start.");
                    for (int i = 4; i < 8; i++) {
                        row[i] = row[i].strip();
                        numeric(in, row[i], true);
                    }
                    out.row(direction(in, row[0]), chr, start, points ? start : fourth,
                            row[4], row[5], row[6], row[7], points ? fourth : "");
                }
            }
        }
    }

    private static void readArms(Path source, Path dir, Map<String, Long> counts) throws IOException {
        try (var in = new Input(source);
             var out = new Output(dir, "arms.tsv", counts,
                     "arm\tgenes\tamp_frequency\tamp_z_score\tamp_q_value\tdel_frequency\tdel_z_score\tdel_q_value")) {
            if (!labels(in.required()).equals(List.of("arm", "# genes", "amp frequency", "amp z-score",
                    "amp q-value", "del frequency", "del z-score", "del q-value")))
                throw in.error("Expected broad_significance_results chromosome arm, gene count, frequencies, z-scores and q-values.");
            Set<String> arms = new HashSet<>();
            for (String[] row; (row = in.next()) != null;) {
                width(in, row, 8);
                String[] v = Arrays.stream(row, 0, 8).map(String::strip).toArray(String[]::new);
                if (v[0].isEmpty() || !arms.add(v[0])) throw in.error("Empty or duplicate chromosome arm '" + v[0] + "'.");
                integer(in, v[1]);
                for (int i : new int[]{2, 4, 5, 7}) {
                    if (!v[i].equals("NaN") && !v[i].equals("NA")) probability(in, v[i]);
                }
                numeric(in, v[3], true);
                numeric(in, v[6], true);
                out.row(v);
            }
        }
    }
}
