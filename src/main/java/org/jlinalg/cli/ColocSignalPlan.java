/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.InvalidPathException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Validate the complete comparison plan before opening any per-trait data. */
final class ColocSignalPlan {
    private ColocSignalPlan() {}

    record Trait(String id, String type, int n, double sdY, double s, Path stats, Path ld) {}
    record Job(String comparison, String group, Trait first, Trait second) {}
    private record GroupPair(String group, Set<String> traits) {}

    private static final int LIMIT = 100_000;
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}");
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern DECIMAL = Pattern.compile(
            "[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final String TRAITS = "trait\ttype\tn\tsdY\ts\tstats\tld";
    private static final String PAIRS = "comparison\tgroup\ttrait1\ttrait2";

    static List<Job> read(Path traits, Path pairs, String method) throws IOException {
        if (!"abf".equals(method) && !"susie".equals(method))
            throw new IOException("Choose abf or susie for the colocalization method");
        Map<String,Trait> catalog = readTraits(traits.toAbsolutePath().normalize(), method.equals("susie"));
        var jobs = new ArrayList<Job>();
        var comparisons = new HashSet<String>();
        var seen = new HashSet<GroupPair>();
        try (var reader = Files.newBufferedReader(pairs, StandardCharsets.UTF_8)) {
            if (!PAIRS.equals(reader.readLine()))
                throw new IOException("Use this exact tab-separated pairs header: " + PAIRS);
            String line;
            while ((line = reader.readLine()) != null) {
                String where = "Pairs line " + (jobs.size() + 2) + ": ";
                String[] f = fields(line, where, 4, jobs.size());
                String comparison = id(f[0], where, "comparison");
                String group = id(f[1], where, "group");
                if (!comparisons.add(comparison))
                    throw new IOException(where + "Repeated comparison ID " + comparison);
                Trait first = catalog.get(id(f[2], where, "trait1"));
                Trait second = catalog.get(id(f[3], where, "trait2"));
                if (first == null || second == null)
                    throw new IOException(where + "Unknown trait " + (first == null ? f[2] : f[3]));
                if (first == second || first.stats().equals(second.stats()))
                    throw new IOException(where + "Compare distinct traits with different stats files");
                if (!seen.add(new GroupPair(group, Set.of(first.id(), second.id()))))
                    throw new IOException(where + "Duplicate or reversed trait pair in group " + group);
                jobs.add(new Job(comparison, group, first, second));
            }
        }
        if (jobs.isEmpty()) throw new IOException("Supply at least one comparison in pairs");
        return List.copyOf(jobs);
    }

    private static Map<String,Trait> readTraits(Path file, boolean susie) throws IOException {
        var traits = new HashMap<String,Trait>();
        try (var reader = Files.newBufferedReader(file, StandardCharsets.UTF_8)) {
            if (!TRAITS.equals(reader.readLine()))
                throw new IOException("Use this exact tab-separated traits header: " + TRAITS);
            String line;
            while ((line = reader.readLine()) != null) {
                String where = "Traits line " + (traits.size() + 2) + ": ";
                String[] f = fields(line, where, 7, traits.size());
                String name = id(f[0], where, "trait");
                if (traits.containsKey(name)) throw new IOException(where + "Repeated trait ID " + name);
                int n = sampleSize(f[2], where);
                double sdY = Double.NaN, s = Double.NaN;
                switch (f[1]) {
                    case "quant" -> {
                        sdY = positive(f[3], where, "sdY");
                        if (!"NA".equals(f[4])) throw new IOException(where + "Use s=NA for quant");
                    }
                    case "cc" -> {
                        if (!"NA".equals(f[3])) throw new IOException(where + "Use sdY=NA for cc");
                        s = positive(f[4], where, "s");
                        if (s >= 1) throw new IOException(where + "Use a case fraction s below 1");
                    }
                    default -> throw new IOException(where + "Choose trait type quant or cc");
                }
                Path stats = path(file, f[5], where, "stats");
                if (!susie && !"NA".equals(f[6])) throw new IOException(where + "Use ld=NA for abf");
                Path ld = susie ? path(file, f[6], where, "ld") : null;
                traits.put(name, new Trait(name, f[1], n, sdY, s, stats, ld));
            }
        }
        if (traits.size() < 2) throw new IOException("Supply at least two distinct traits");
        return traits;
    }

    private static String[] fields(String line, String where, int count, int rows) throws IOException {
        if (rows >= LIMIT) throw new IOException(where + "Split the plan into files of at most " + LIMIT + " rows");
        String[] f = line.split("\t", -1);
        if (f.length != count) throw new IOException(where + "Expected " + count + " tab-separated fields");
        for (String value : f)
            if (value.chars().anyMatch(Character::isISOControl))
                throw new IOException(where + "Remove control characters");
        return f;
    }

    private static String id(String text, String where, String field) throws IOException {
        if (!ID.matcher(text).matches())
            throw new IOException(where + "Invalid " + field + " ID. Use 1–128 letters, digits, _, ., : or - starting with a letter or digit");
        return text;
    }

    private static int sampleSize(String text, String where) throws IOException {
        try {
            if (INTEGER.matcher(text).matches()) {
                int n = Integer.parseInt(text);
                if (n >= 3) return n;
            }
        } catch (NumberFormatException ignored) { /* Outside int range. */ }
        throw new IOException(where + "Supply an integer n from 3 to " + Integer.MAX_VALUE);
    }

    private static double positive(String text, String where, String field) throws IOException {
        if (DECIMAL.matcher(text).matches()) {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value) && value > 0) return value;
        }
        throw new IOException(where + "Supply a positive finite decimal for " + field);
    }

    private static Path path(Path file, String value, String where, String field) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.equals("NA"))
            throw new IOException(where + "Supply a file path for " + field);
        try {
            Path result = file.resolveSibling(value).normalize();
            if (!result.isAbsolute()) throw new IOException(where + "Cannot resolve " + field + " against traits file");
            return result;
        } catch (InvalidPathException e) {
            throw new IOException(where + "Invalid path for " + field, e);
        }
    }
}
