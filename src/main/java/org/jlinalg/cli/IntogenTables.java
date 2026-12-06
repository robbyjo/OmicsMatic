/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.*;

final class IntogenTables {
    private IntogenTables() {}

    static final List<String> METHODS = List.of("oncodriveclustl", "dndscv", "oncodrivefml",
            "hotmaps", "smregions", "cbase", "mutpanning");

    // Original .step1b and .step2 files are gzip streams without a .gz suffix.
    static BufferedReader reader(Path path) throws IOException {
        var raw = new BufferedInputStream(Files.newInputStream(path));
        try {
            raw.mark(2);
            boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(raw) : raw, StandardCharsets.UTF_8));
        } catch (IOException e) {
            raw.close();
            throw e;
        }
    }

    static CSVParser open(Path path, Collection<String> columns) throws IOException {
        var reader = reader(path);
        try {
            CSVParser table = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                    .setIgnoreEmptyLines(true).setIgnoreSurroundingSpaces(false)
                    .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get().parse(reader);
            for (String column : columns) {
                if (!table.getHeaderMap().containsKey(column))
                    throw new IOException(path.getFileName()+" is missing column "+column);
            }
            return table;
        } catch (RuntimeException | IOException e) {
            reader.close();
            throw e;
        }
    }

    static double numeric(String raw) throws IOException {
        String value = raw.strip();
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "", "na", "n/a", "nan", "-nan", "<na>", "null", "none", "#n/a" -> Double.NaN;
            case "inf", "+inf", "infinity", "+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(value); }
                catch (NumberFormatException e) { throw new IOException("Non-numeric table value: "+value, e); }
            }
        };
    }

    static double[] weights(Path file) throws IOException {
        var columns = new ArrayList<>(METHODS);
        columns.add("Objective_Function");
        try (var table = open(file, columns)) {
            var rows = table.iterator();
            if (!rows.hasNext()) throw new IOException("The optimized weight table contains no rows");
            var first = rows.next();
            var result = new double[METHODS.size()];
            for (int i = 0; i < result.length; i++) result[i] = numeric(first.get(METHODS.get(i)));
            return result;
        }
    }

    static Set<String> symbols(Path file) throws IOException {
        Set<String> result = new HashSet<>();
        try (var table = open(file,List.of("Gene Symbol"))) {
            for (var row : table) result.add(row.get("Gene Symbol"));
        }
        return result;
    }

    static String number(double value) {
        return Double.isNaN(value) ? "" : Double.toString(value);
    }
}
