/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;

/** Input contracts shared by the PHM study preparation commands. */
final class PhmTables {
    private PhmTables() {}

    record Locus(String feature, int chrom, int tss) {}

    static CSVParser open(Path file, String... required) throws IOException {
        CSVParser table = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get()
                .parse(FollowupSupport.textReader(file));
        List<String> header = table.getHeaderNames();
        if (header.contains("") || new HashSet<>(header).size() != header.size()
                || !header.containsAll(List.of(required))) {
            table.close();
            throw new IOException("Check " + file + " for unique column names including " + Arrays.toString(required));
        }
        return table;
    }

    static String field(CSVRecord row, String name) throws IOException {
        if (!row.isConsistent() || row.get(name).isBlank()) {
            throw new IOException("Missing " + name + " or inconsistent fields at row " + row.getRecordNumber());
        }
        return row.get(name);
    }

    static double number(CSVRecord row, String name) throws IOException {
        return number(field(row, name), name);
    }

    static double number(String value, String name) throws IOException {
        try {
            double n = Double.parseDouble(value);
            if (Double.isFinite(n)) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite " + name + ", found " + value);
    }

    static int positive(String value, String name) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n > 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a positive integer for " + name + ", found " + value);
    }

    static int chrom(String value) {
        String key = value.startsWith("chr") ? value.substring(3) : value;
        try {
            int n = Integer.parseInt(key);
            if (n >= 1 && n <= 22) return n;
        } catch (NumberFormatException ignored) {}
        return 0;
    }

    static List<Locus> loci(Path file) throws IOException {
        var result = new ArrayList<Locus>();
        var seen = new HashSet<String>();
        try (var tss = open(file, "feature", "chrom", "tss")) {
            for (CSVRecord r : tss) {
                String id = field(r, "feature");
                if (!seen.add(id)) throw new IOException("Repeated TSS feature " + id);
                int c = chrom(field(r, "chrom"));
                if (c != 0) result.add(new Locus(id, c, positive(field(r, "tss"), "tss")));
            }
        }
        result.sort(Comparator.comparingInt(Locus::chrom).thenComparingInt(Locus::tss));
        if (result.isEmpty()) throw new IOException("Supply at least one autosomal TSS");
        return result;
    }

    static Impute5Original.Pin input(Map<String,String> opts, String name) throws IOException {
        return Impute5Original.Pin.read(Path.of(FollowupSupport.required(opts, name)).toAbsolutePath().normalize());
    }

    static boolean flag(Map<String,String> opts, String name, boolean fallback) throws IOException {
        String value = opts.getOrDefault(name, Boolean.toString(fallback));
        if ("true".equalsIgnoreCase(value)) return true;
        if ("false".equalsIgnoreCase(value)) return false;
        throw new IOException("--" + name + " requires true or false");
    }
}
