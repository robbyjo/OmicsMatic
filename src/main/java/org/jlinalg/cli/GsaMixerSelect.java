/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Separate the stated P131 criteria from MAGMA's family-wise selection. */
final class GsaMixerSelect {
    private GsaMixerSelect() { }
    private record Family(String trait, String collection) { }
    private record Key(Family family, String set) { }
    private record Entry(Key key, double enrich, double aic, double p, String genes) { }
    private static final List<String> HEADER = List.of("trait","collection","set","ngenes","enrich","mixer_aic","magma_p","tested_sets",
            "bonferroni_threshold","positive_aic","exploratory","magma_prefilter","magma_enriched","intersection");

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean external = opts.containsKey("magma-sets");
        var magma = external ? GsaMixerReport.magma(GsaMixerNative.input(opts,"magma-sets"),"FULL_NAME") : Map.<String,List<Double>>of();
        int supplied = opts.containsKey("magma-tests") ? FollowupSupport.integer(opts,"magma-tests",1,1,Integer.MAX_VALUE) : 0;
        if (external && supplied != 0 && supplied != magma.size())
            throw new IllegalArgumentException("--magma-tests disagrees with the number of distinct sets in the full MAGMA file");
        Set<String> eligible = opts.containsKey("set-list") ? readNames(GsaMixerNative.input(opts,"set-list")) : null;
        Map<Family,Integer> families = new LinkedHashMap<>();
        List<Entry> entries = new ArrayList<>();
        Set<Key> keys = new HashSet<>();
        long outside = 0;
        try (var t = new GsaMixerTable(GsaMixerNative.input(opts,"enrichment"),false)) {
            String nameCol = t.column("set","GO");
            String aicCol = t.has("mixer_aic") ? "mixer_aic" : t.has("MIXER_AIC") ? "MIXER_AIC" : t.has("loglike_aic") ? "loglike_aic" : null;
            String pCol = t.has("magma_p") ? "magma_p" : t.has("MAGMA_P") ? "MAGMA_P" : null;
            if (aicCol == null && pCol == null && !external) throw t.invalid("Supply at least one source of AIC or MAGMA P");
            t.require("enrich");
            while (t.next()) {
                String name = t.get(nameCol);
                if (name.isBlank()) throw t.invalid("Empty set name");
                boolean keep = eligible != null ? eligible.contains(name) : nameCol.equals("set") || GsaMixerReport.isGoSet(name);
                if (!keep) { outside++; continue; }
                Family family = new Family(t.has("trait") ? t.get("trait") : "",t.has("collection") ? t.get("collection") : "");
                Key key = new Key(family,name);
                if (!keys.add(key)) throw t.invalid("Repeated result for " + key);
                int n = external ? magma.size() : supplied;
                if (t.has("tested_sets") && !t.get("tested_sets").isBlank()) {
                    int rowN = Integer.parseInt(t.get("tested_sets"));
                    if (rowN < 1 || (n != 0 && n != rowN)) throw t.invalid("Inconsistent tested-set count");
                    n = rowN;
                }
                if (n > 0) {
                    Integer old = families.putIfAbsent(family,n);
                    if (old != null && old != n) throw t.invalid("Changing multiple-testing denominator for " + family);
                }
                double p = pCol == null ? Double.NaN : GsaMixerTable.probability(t.get(pCol));
                if (external) {
                    List<Double> matches = magma.get(name);
                    if (matches != null && matches.size() != 1) throw t.invalid("Ambiguous MAGMA result for " + name);
                    double joined = matches == null ? Double.NaN : matches.get(0);
                    if (!Double.isNaN(p) && Double.compare(p,joined) != 0) throw t.invalid("Inline and external MAGMA P disagree at " + name);
                    p = joined;
                }
                String genes = t.has("ngenes") ? t.get("ngenes") : t.has("NGENES") ? t.get("NGENES") : "";
                entries.add(new Entry(key,t.number("enrich"),aicCol == null ? Double.NaN : t.number(aicCol),p,genes));
            }
        }
        if (entries.isEmpty()) warnings.add("No gene sets matched the input. For raw non-GO collections supply --set-list with the tested identifiers.");
        if (external && entries.stream().map(e -> e.key.family).distinct().count() > 1)
            throw new IllegalArgumentException("An external MAGMA result covers one trait and tested family. Run each separately or use inline P and tested_sets.");
        // Rank within each family by decreasing enrichment. Java's stable sort retains input order on ties.
        Comparator<Entry> order = Comparator.comparing((Entry e) -> e.key.family.trait)
                .thenComparing(e -> e.key.family.collection)
                .thenComparingDouble(e -> Double.isNaN(e.enrich) ? Double.POSITIVE_INFINITY : -e.enrich);
        entries.sort(order);
        Map<String,List<String[]>> outputs = new LinkedHashMap<>();
        for (String name : List.of("decisions","positive-aic","exploratory","magma-prefilter","magma-enriched","intersection"))
            outputs.put(name,new ArrayList<>());
        int unassessed = 0, noAic = 0;
        for (Entry e : entries) {
            int n = families.getOrDefault(e.key.family,0);
            boolean hasAic = !Double.isNaN(e.aic), hasEnrich = !Double.isNaN(e.enrich), hasP = !Double.isNaN(e.p);
            boolean assessable = n != 0 && hasP;
            boolean positive = hasAic && e.aic > 0, enriched = hasEnrich && e.enrich > 1;
            boolean conservative = assessable && e.p < 0.05 / n, exploratory = positive && enriched;
            if (!assessable) unassessed++;
            if (!hasAic) noAic++;
            String[] row = {e.key.family.trait,e.key.family.collection,e.key.set,e.genes,value(e.enrich),value(e.aic),value(e.p),
                n == 0 ? "" : Integer.toString(n),n == 0 ? "" : Double.toString(0.05 / n),flag(hasAic,positive),
                flag(hasAic && hasEnrich,exploratory),flag(assessable,conservative),flag(assessable && hasEnrich,conservative && enriched),
                flag(assessable && hasAic && hasEnrich,conservative && exploratory)};
            outputs.get("decisions").add(row);
            if (positive) outputs.get("positive-aic").add(row);
            if (exploratory) outputs.get("exploratory").add(row);
            if (conservative) outputs.get("magma-prefilter").add(row);
            if (conservative && enriched) outputs.get("magma-enriched").add(row);
            if (conservative && exploratory) outputs.get("intersection").add(row);
        }
        Map<String,Integer> counts = new LinkedHashMap<>();
        for (var e : outputs.entrySet()) {
            FollowupSupport.table(dir.resolve(e.getKey() + ".tsv"), HEADER, e.getValue());
            counts.put(e.getKey(),e.getValue().size());
        }
        if (unassessed > 0) warnings.add("MAGMA selection is unassessed for " + unassessed + " rows. Supply each raw P and its tested family size, or one complete MAGMA file. Selected row counts cannot supply the denominator.");
        if (noAic > 0) warnings.add("AIC is unavailable for " + noAic + " rows. Supply unrounded original loglike_aic to assess their exploratory and intersection criteria.");
        manifest.put("output_counts",counts); manifest.put("out_of_scope_rows",outside);
        manifest.put("comparison","strict inequalities; Bonferroni uses distinct tested sets in each family");
    }

    static Set<String> readNames(Path path) throws IOException {
        var names = new LinkedHashSet<String>();
        try (var reader = FollowupSupport.textReader(path)) {
            boolean first = true;
            for (String s; (s = reader.readLine()) != null;) {
                if (s.isBlank() || s.startsWith("#")) continue;
                if (first && (s.equals("GO") || s.equals("set"))) { first = false; continue; }
                first = false;
                if (s.contains("\t")) throw new IllegalArgumentException("Expected one set identifier per line in " + path);
                names.add(s);
            }
        }
        return names;
    }
    private static String flag(boolean available, boolean result) { return available ? Boolean.toString(result) : ""; }
    private static String value(double value) { return Double.isNaN(value) ? "" : Double.toString(value); }
}
