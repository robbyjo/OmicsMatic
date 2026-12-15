/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

final class GenomeStudioInputs {
    private GenomeStudioInputs() {}

    record Marker(String chromosome, String id, String distance, int position) {
        String mapLine() {
            return chromosome + "\t" + id + "\t" + distance + "\t" + position;
        }
    }

    static String id(String value, String field) throws IOException {
        if (value.isEmpty() || value.chars().anyMatch(Character::isWhitespace)) {
            throw new IOException("Empty or whitespace-containing " + field + " cannot be written to PLINK");
        }
        return value;
    }

    static int position(String value, String marker) throws IOException {
        try {
            int position = Integer.parseInt(value);
            if (position >= 0) return position;
        } catch (NumberFormatException ignored) {
            // Add the marker ID to the error below.
        }
        throw new IOException("Invalid base-pair position for " + marker + ": " + value);
    }

    static Map<String, Marker> coordinates(Path path) throws IOException {
        var result = new HashMap<String, Marker>();
        try (var in = GwasE2gTsv.open(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("\\s+");
                if (f.length != 4) throw new IOException("Expected four PLINK MAP fields in " + path);
                double distance = Double.parseDouble(f[2]);
                if (!Double.isFinite(distance)) throw new IOException("Invalid genetic distance for " + f[1]);
                var marker = new Marker(f[0], f[1], f[2], position(f[3], f[1]));
                if (result.putIfAbsent(f[1], marker) != null) throw new IOException("Duplicate MAP marker " + f[1]);
            }
        }
        return result;
    }

    static Map<String, String> families(Path path) throws IOException {
        var result = new LinkedHashMap<String, String>();
        try (var in = GwasE2gTsv.open(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("\\s+");
                if (f.length != 6 || f[1].equals("0") || !Set.of("0", "1", "2").contains(f[4])) {
                    throw new IOException("Supply six PLINK FAM fields with an individual ID and sex code 0, 1 or 2");
                }
                try {
                    if (!Double.isFinite(Double.parseDouble(f[5]))) throw new NumberFormatException();
                } catch (NumberFormatException invalid) {
                    throw new IOException("Invalid numeric PLINK FAM phenotype for " + f[1]);
                }
                if (result.putIfAbsent(f[1], String.join("\t", f)) != null) {
                    throw new IOException("Ambiguous sample ID in FAM: " + f[1]);
                }
            }
        }
        return result;
    }

    static Set<String> excluded(Path path) throws IOException {
        var names = new HashSet<String>();
        try (var in = GwasE2gTsv.open(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (!line.isBlank()) names.add(id(line.strip(), "excluded marker ID"));
            }
        }
        return names;
    }

    record Columns(Map<String, Integer> names, org.apache.commons.csv.CSVFormat format) {}

    static Columns header(BufferedReader in, Path file) throws IOException {
        String line;
        boolean inHeader = false;
        while ((line = in.readLine()) != null) {
            if (line.startsWith("\uFEFF")) line = line.substring(1);
            if (line.isBlank()) continue;
            String section = line.strip().replaceFirst("[,\\t]+$", "");
            if (section.equals("[Header]")) { inHeader = true; continue; }
            if (section.equals("[Data]")) { inHeader = false; continue; }
            if (inHeader) continue;
            char delimiter = line.contains("\t") ? '\t' : ',';
            var format = org.apache.commons.csv.CSVFormat.RFC4180.builder()
                    .setDelimiter(delimiter).setIgnoreEmptyLines(true).get();
            var columns = new HashMap<String, Integer>();
            try (var parser = format.parse(new java.io.StringReader(line))) {
                var record = parser.iterator().next();
                for (int i = 0; i < record.size(); i++) {
                    String name = record.get(i).strip();
                    if (columns.putIfAbsent(name, i) != null) {
                        throw new IOException("Duplicate Final Report column " + name + " in " + file);
                    }
                }
            }
            return new Columns(columns, format);
        }
        throw new IOException("Missing Final Report column header in " + file);
    }

    static int require(Map<String, Integer> columns, String name) throws IOException {
        // GWASdata preserves legacy exports whose column names went through R make.names.
        Integer literal = columns.get(name);
        String normalized = name.replaceAll("[^A-Za-z0-9._]", ".");
        Integer legacy = columns.get(normalized);
        if (literal != null && legacy != null && !literal.equals(legacy)) {
            throw new IOException("Ambiguous original and normalized column for " + name);
        }
        if (literal != null) return literal;
        if (legacy != null) return legacy;
        throw new IOException("Export the '" + name + "' column in the GenomeStudio Final Report");
    }

    static java.util.List<Path> reports(Map<String, String> options) throws IOException {
        if (options.containsKey("report") == options.containsKey("report-list")) {
            throw new IOException("Provide exactly one of --report or --report-list");
        }
        if (options.containsKey("report")) return java.util.List.of(Path.of(options.get("report")));
        Path list = Path.of(options.get("report-list")).toAbsolutePath();
        var reports = new java.util.ArrayList<Path>();
        try (var lines = GwasE2gTsv.open(list)) {
            String line;
            while ((line = lines.readLine()) != null) {
                if (!line.isBlank()) reports.add(list.getParent().resolve(line.strip()).normalize());
            }
        }
        if (reports.isEmpty()) throw new IOException("Empty Final Report path list " + list);
        return reports;
    }
}
