/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** The original GO intervals are inclusive in genomic coordinates, with one vote per SNP and set. */
final class GsaMixerRegions {
    static final long OFFSET = 10_000_000_000L;
    record Span(long start, long end) { } // end is exclusive
    static final class Group {
        final ArrayList<Span> regions = new ArrayList<>();
        long geneRows;
        double[] sum;
        final Map<Integer,Chromosome> byChromosome = new LinkedHashMap<>();
        void accumulate(int chr, float h2, double baseline, float heterozygosity, float[] draws) {
            var sums = byChromosome.computeIfAbsent(chr,key -> new Chromosome(draws.length));
            sums.h2 += h2;
            sums.baseline += baseline;
            sums.heterozygosity += heterozygosity;
            for (int d=0; d<draws.length; d++) sums.draws[d] += draws[d];
        }
    }
    private static final class Chromosome {
        float h2, heterozygosity;
        double baseline;
        final float[] draws;
        Chromosome(int count) { draws = new float[count]; }
    }

    final Map<String, Group> groups = new LinkedHashMap<>();
    final long[] boundaries;
    private final Map<Integer,List<Event>> events = new HashMap<>();
    private final Set<Group> active = new LinkedHashSet<>();
    private final List<Group> intergenic;
    private int cursor;

    GsaMixerRegions(Path input, int extend) throws IOException {
        groups.put("base", new Group());
        // The same gene intervals recur in many sets, especially leave-one-out sets.
        Map<Span,Span> distinct = new HashMap<>();
        try (var table = new GsaMixerTable(input,false)) {
            table.require("GO","GENE","CHR","FROM","TO");
            while (table.next()) {
                String set = table.get("GO");
                if (set.isBlank() || set.equals("base")) throw table.invalid("Unexpected GO label '" + set + "'");
                int chr = chromosome(table.get("CHR"));
                long first = position(table.get("FROM")), last = position(table.get("TO"));
                if (last < first) throw table.invalid("TO precedes FROM");
                long offset = chr * OFFSET;
                Span candidate = new Span(offset + first - extend, offset + last + extend + 1);
                Span interval = distinct.computeIfAbsent(candidate, key -> key);
                Group group = groups.computeIfAbsent(set, key -> new Group());
                group.regions.add(interval);
                if (!table.get("GENE").isBlank()) group.geneRows++;
            }
        }
        if (distinct.isEmpty()) throw new IllegalArgumentException("The set annotation contains no intervals");
        var endpoints = new TreeSet<Long>();
        distinct.keySet().forEach(s -> { endpoints.add(s.start); endpoints.add(s.end); });
        boundaries = endpoints.stream().mapToLong(Long::longValue).toArray();
        intergenic = List.of(groups.get("base"));
        for (var group : groups.values()) {
            merge(group.regions);
            for (var span : group.regions) {
                events.computeIfAbsent(Arrays.binarySearch(boundaries,span.start),k -> new ArrayList<>()).add(new Event(group,true));
                events.computeIfAbsent(Arrays.binarySearch(boundaries,span.end),k -> new ArrayList<>()).add(new Event(group,false));
            }
            group.regions.clear();
        }
    }

    static int chromosome(String value) {
        int chr = Integer.parseInt(value);
        if (chr < 1 || chr >= 100) throw new IllegalArgumentException("Invalid numeric chromosome " + value);
        return chr;
    }

    static long position(String value) {
        long bp = Long.parseLong(value);
        if (bp < 0 || bp >= OFFSET) throw new IllegalArgumentException("Invalid base-pair position " + value);
        return bp;
    }

    private static void merge(List<Span> spans) {
        if (spans.isEmpty()) return;
        spans.sort(Comparator.comparingLong(Span::start).thenComparingLong(Span::end));
        int used = 0;
        for (Span s : spans) {
            if (used == 0 || s.start > spans.get(used - 1).end) {
                spans.set(used++, s);
            } else {
                Span previous = spans.get(used - 1);
                if (s.end > previous.end) spans.set(used - 1,new Span(previous.start,s.end));
            }
        }
        spans.subList(used,spans.size()).clear();
    }

    private record Event(Group group, boolean begin) { }

    /** Move in either direction so unsorted BIM inputs still accumulate in original SNP order. */
    Iterable<Group> memberships(long coordinate) {
        int index = Arrays.binarySearch(boundaries,coordinate);
        int next = index >= 0 ? index + 1 : -index - 1;
        while (cursor < next) apply(events.get(cursor++),true);
        while (cursor > next) apply(events.get(--cursor),false);
        return active.isEmpty() ? intergenic : active;
    }

    private void apply(List<Event> changes, boolean forward) {
        if (changes == null) return;
        for (var change : changes) {
            if (change.begin == forward) active.add(change.group);
            else active.remove(change.group);
        }
    }

    void finish(int draws) {
        for (var group : groups.values()) {
            group.sum = new double[3+draws];
            float het = 0;
            for (var chromosome : group.byChromosome.values()) {
                // Upstream initializes full/draw sums as float64; heterozygosity stays float32.
                group.sum[0] += chromosome.h2;
                group.sum[1] += chromosome.baseline;
                het += chromosome.heterozygosity;
                for (int d=0; d<draws; d++) group.sum[3+d] += chromosome.draws[d];
            }
            group.sum[2] = het;
            group.byChromosome.clear();
        }
    }
}
