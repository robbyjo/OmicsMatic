/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import static org.jlinalg.cli.FollowupSupport.*;

record RegenieMasks(String rule, String test, List<Bin> bins, List<Gene> genes,
                    Map<String,Set<String>> definitions) {
    record Site(String id, String category, long index, long fixed) {
        Site(String id, String category, long index) { this(id, category, index, -1); }
    }
    record Gene(String name, int chr, int pos, List<Site> sites) {}
    record Bin(String label, double cutoff) {}
    private record Group(int chr, int pos, Map<String,String> members) {}
    private record Location(int chr, long index) {}

    static Map<String,String> traitOptions(Map<String,String> options) {
        var copy = new HashMap<>(options);
        copy.keySet().removeAll(Set.of("annotations", "set-list", "masks", "mask-rule", "aaf-bins", "test"));
        return copy;
    }

    private static String label(double f) {
        if (f == 1) return "all";
        String[] parts = String.format(Locale.ROOT, "%.6g", f).split("e");
        return parts[0].replaceFirst("0+$", "").replaceFirst("\\.$", "")
                + (parts.length == 2 ? "e" + parts[1] : "");
    }

    static List<Bin> cutoffs(String csv) throws IOException {
        var labels = new HashSet<String>();
        var bins = new ArrayList<Bin>();
        bins.add(new Bin("singleton", 0));
        for (String token : csv.split(",", -1)) {
            if (!token.equals("all") && !token.matches("(?:[0-9]+\\.?[0-9]*|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"))
                throw new IOException("Specify decimal --aaf-bins or all");
            double f = token.equals("all") ? 1 : Double.parseDouble(token);
            if (!(f >= 1e-7 && f <= 1) || !labels.add(label(f)) || labels.size() > 12)
                throw new IOException("Require up to 12 distinct AAF bin labels with cutoffs from 1e-7 to 1");
            bins.add(new Bin(label(f), f));
        }
        bins.sort(Comparator.comparingDouble(Bin::cutoff));
        return bins;
    }

    @FunctionalInterface
    private interface Entry { void accept(String[] fields) throws IOException; }

    private static void readRows(Map<String,String> o, String option, Map<Path,String> hashes,
                                 int width, Entry consumer) throws IOException {
        var file = AnalysisFileSupport.input(o, option);
        hashes.put(file.path(), file.sha256());
        try (var reader = textReader(file.path())) {
            int line = 0;
            for (String row; (row = reader.readLine()) != null;) {
                line++;
                if (row.isBlank()) continue;
                String[] fields = row.strip().split("\\s+");
                if (fields.length != width) throw new IOException("Expected " + width + " fields in --" + option + " line " + line);
                int scalarFields = width == 3 ? width : width - 1;
                for (int i = 0; i < scalarFields; i++)
                    if (fields[i].contains(",")) throw new IOException("Unexpected comma in --" + option + " line " + line);
                consumer.accept(fields);
            }
        }
        file.check();
    }

    private static Set<String> members(String csv, String name) throws IOException {
        var values = new LinkedHashSet<String>();
        for (String id : csv.split(",", -1))
            if (id.isEmpty() || !values.add(id)) throw new IOException("Empty or duplicate member in " + name);
        return values;
    }

    static RegenieMasks read(Map<String,String> o, RegenieInputs.Genotypes bed, Map<Path,String> hashes,
                             List<String> warnings) throws IOException {
        String test = coding(o);
        String rule = required(o, "mask-rule");
        return readFiles(o, bed, hashes, warnings, rule, test);
    }

    static String coding(Map<String,String> o) throws IOException {
        String rule = required(o, "mask-rule");
        String test = switch (o.getOrDefault("test", "additive")) {
            case "additive" -> "ADD";
            case "dominant" -> "DOM";
            case "recessive" -> "REC";
            default -> throw new IOException("Choose additive, dominant or recessive for --test");
        };
        if (!Set.of("max", "sum", "comphet").contains(rule))
            throw new IOException("Choose max, sum or comphet for --mask-rule");
        if (rule.equals("sum") && !test.equals("ADD")) throw new IOException("Sum masks require additive coding");
        return test;
    }

    private static RegenieMasks readFiles(Map<String,String> o, RegenieInputs.Genotypes bed, Map<Path,String> hashes,
                                          List<String> warnings, String rule, String test) throws IOException {
        var bins = cutoffs(required(o, "aaf-bins"));
        var groups = new LinkedHashMap<String,Group>();
        var locations = new HashMap<String,Location>();
        readRows(o, "set-list", hashes, 4, f -> {
            int chr = Integer.parseInt(f[1]), pos = Integer.parseInt(f[2]);
            if (chr < 1 || chr > 22 || !Integer.toString(chr).equals(f[1]) || pos <= 0)
                throw new IOException("Require autosome 1-22 and positive set position for " + f[0]);
            var ids = new LinkedHashMap<String,String>();
            for (String id : members(f[3], f[0])) {
                ids.put(id, null);
                locations.put(id, null);
            }
            if (groups.put(f[0], new Group(chr, pos, ids)) != null) throw new IOException("Duplicate set " + f[0]);
        });
        var definitions = new LinkedHashMap<String,Set<String>>();
        readRows(o, "masks", hashes, 2, f -> {
            if (definitions.put(f[0], members(f[1], f[0])) != null) throw new IOException("Duplicate mask " + f[0]);
        });
        if (groups.isEmpty() || definitions.isEmpty()) throw new IOException("Provide nonempty sets and masks");
        long[] ignored = {0};
        readRows(o, "annotations", hashes, 3, f -> {
            var group = groups.get(f[1]);
            if (group == null || !group.members.containsKey(f[0])) ignored[0]++;
            else if (group.members.put(f[0], f[2]) != null)
                throw new IOException("Duplicate annotation for " + f[0] + " in " + f[1]);
        });
        if (ignored[0] > 0) warnings.add("Ignored " + ignored[0] + " annotations outside the supplied set memberships.");
        try (var bim = Files.newBufferedReader(bed.files().get(1))) {
            long index = 0;
            for (String row; (row = bim.readLine()) != null; index++) {
                String[] f = row.strip().split("\\s+");
                if (!locations.containsKey(f[1])) continue;
                int chr = Integer.parseInt(f[0]);
                if (!Integer.toString(chr).equals(f[0]) || Integer.parseInt(f[3]) <= 0 || f[4].equals(f[5])
                        || RegenieQt.unknown(f[4]) || RegenieQt.unknown(f[5]))
                    throw new IOException("Invalid chromosome, position or alleles at " + f[1]);
                if (locations.put(f[1], new Location(chr, index)) != null)
                    throw new IOException("Duplicate BIM variant " + f[1]);
            }
        }
        var genes = new ArrayList<Gene>();
        var names = new HashSet<String>();
        for (var entry : groups.entrySet()) {
            var group = entry.getValue();
            var sites = new ArrayList<Site>();
            for (var member : group.members.entrySet()) {
                var locus = locations.get(member.getKey());
                if (locus == null || locus.chr != group.chr)
                    throw new IOException("Missing or wrong-chromosome BIM variant " + member.getKey() + " in " + entry.getKey());
                if (member.getValue() == null)
                    throw new IOException("Missing annotation for " + member.getKey() + " in " + entry.getKey());
                sites.add(new Site(member.getKey(), member.getValue(), locus.index));
            }
            for (String mask : definitions.keySet())
                if (!names.add(entry.getKey() + "." + mask)) throw new IOException("Ambiguous set and mask names");
            sites.sort(Comparator.comparingLong(Site::index));
            genes.add(new Gene(entry.getKey(), group.chr, group.pos, sites));
        }
        genes.sort(Comparator.comparingInt(Gene::chr));
        return new RegenieMasks(rule, test, bins, genes, definitions);
    }
}
