/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.csv.DuplicateHeaderMode;

/** Quoted MaxQuant TSV records with the column spellings produced by R's read.delim. */
final class ArtmsNativeTable implements AutoCloseable {
    final CSVParser rows;
    private final Map<String, String> headers = new HashMap<>();
    private final Path path;

    ArtmsNativeTable(Path path) throws IOException {
        this.path = path;
        BufferedReader input = GwasE2gTsv.open(path);
        try {
            rows = CSVFormat.RFC4180.builder().setDelimiter('\t').setHeader().setSkipHeaderRecord(true)
                    .setIgnoreEmptyLines(true).setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get().parse(input);
            for (String raw : rows.getHeaderNames()) {
                String normalized = raw.replaceFirst("^\uFEFF", "").replaceAll("[^\\p{L}\\p{N}._]", ".");
                if (headers.put(normalized, raw) != null)
                    throw new IOException("Ambiguous MaxQuant column " + normalized + " in " + path);
            }
        } catch (Exception e) {
            input.close();
            throw e;
        }
    }

    String find(String... alternatives) {
        for (String name : alternatives) if (headers.containsKey(name)) return headers.get(name);
        return null;
    }

    String require(String... alternatives) throws IOException {
        String name = find(alternatives);
        if (name == null) throw new IOException("Missing " + String.join(" or ", alternatives) + " in " + path);
        return name;
    }

    void check(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw new IOException("Incorrect field count in " + path + " on row " + row.getRecordNumber());
    }

    static String design(String value) throws IOException {
        if (value.isEmpty() || value.equals("NA") || value.contains("___") || value.matches("(?s).*[\\t\\r\\n].*"))
            throw new IOException("Supply nonempty design identifiers without tabs, line breaks or the artMS ___ separator");
        return value;
    }

    static String field(String value) throws IOException {
        if (value.indexOf('\t') >= 0 || value.indexOf('\n') >= 0 || value.indexOf('\r') >= 0)
            throw new IOException("A retained identifier contains a tab or line break and cannot be represented in artMS unquoted TSV");
        return value;
    }

    static double numeric(String value) throws IOException {
        return switch (value) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(value); }
                catch (NumberFormatException e) { throw new IOException("Expected a numeric value or NA: " + value, e); }
            }
        };
    }

    static String format(double value) {
        if (Double.isNaN(value)) return "NA";
        if (value == Double.POSITIVE_INFINITY) return "Inf";
        if (value == Double.NEGATIVE_INFINITY) return "-Inf";
        if (Math.abs(value) < 9.0e15 && value == (long) value) return Long.toString((long) value);
        return Double.toString(value);
    }

    @Override public void close() throws IOException { rows.close(); }
}
