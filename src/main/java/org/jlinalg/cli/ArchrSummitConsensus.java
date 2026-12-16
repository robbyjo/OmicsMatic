/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import java.util.function.ToDoubleFunction;

/** Score-ranked ArchR selection, with zero-based summit coordinates. */
final class ArchrSummitConsensus {
    private ArchrSummitConsensus() {}

    static final class Peak {
        final String chrom, group, replicate, name;
        final long summit;
        final double score;
        double replicateQuantile, groupQuantile, gc;
        int support;

        Peak(String chrom, long summit, String group, String replicate, String name, double score) {
            this.chrom = chrom;
            this.summit = summit;
            this.group = group;
            this.replicate = replicate;
            this.name = name;
            this.score = score;
        }
    }

    // R round() compares distances to the two representable decimal endpoints.
    static double roundFraction(double x, int scale) {
        double scaled = x * scale;
        long low = (long) Math.floor(scaled);
        double a = (double) low / scale;
        double b = Math.ceil(scaled) / scale;
        double da = x - a, db = b - x;
        return db < da || (db == da && (low & 1L) != 0) ? b : a;
    }

    private static void quantiles(List<Peak> peaks, boolean group) {
        ToDoubleFunction<Peak> value = group ? p -> p.replicateQuantile : p -> p.score;
        var sorted = new ArrayList<>(peaks);
        sorted.sort(Comparator.comparingDouble(value));
        for (int first = 0; first < sorted.size();) {
            int end = first + 1;
            double score = value.applyAsDouble(sorted.get(first));
            while (end < sorted.size() && value.applyAsDouble(sorted.get(end)) == score) end++;
            // ArchR truncates the average of one-based tied ranks before dividing.
            long rank = ((long) first + 1 + end) / 2;
            double quantile = roundFraction((double) rank / sorted.size(), 1000);
            for (int i = first; i < end; i++) {
                if (group) sorted.get(i).groupQuantile = quantile;
                else sorted.get(i).replicateQuantile = quantile;
            }
            first = end;
        }
    }

    private static boolean overlaps(NavigableSet<Long> centers, long center, int flank) {
        if (centers == null) return false;
        long distance = 2L * flank;
        Long first = centers.ceiling(center - distance);
        return first != null && first <= center + distance;
    }

    static List<Peak> nonOverlapping(List<Peak> peaks, ToDoubleFunction<Peak> rank,
                                     Comparator<Peak> genomicOrder, int flank) {
        var sorted = new ArrayList<>(peaks);
        sorted.sort(Comparator.comparingDouble(rank).reversed().thenComparing(genomicOrder));
        var chosen = new ArrayList<Peak>();
        var centers = new HashMap<String, NavigableSet<Long>>();
        for (Peak p : sorted) {
            var chr = centers.computeIfAbsent(p.chrom, c -> new TreeSet<>());
            if (!overlaps(chr, p.summit, flank)) {
                chr.add(p.summit);
                chosen.add(p);
            }
        }
        chosen.sort(genomicOrder);
        return chosen;
    }

    static List<Peak> reproducible(SortedMap<String, List<Peak>> replicates,
                                   Comparator<Peak> genomicOrder, int flank, int minReplicates) {
        var combined = new ArrayList<Peak>();
        var indices = new ArrayList<Map<String, NavigableSet<Long>>>();
        for (var replicate : replicates.values()) {
            List<Peak> selected = nonOverlapping(replicate, p -> p.score, genomicOrder, flank);
            quantiles(selected, false);
            combined.addAll(selected);
            var byChrom = new HashMap<String, NavigableSet<Long>>();
            for (Peak p : selected)
                byChrom.computeIfAbsent(p.chrom, c -> new TreeSet<>()).add(p.summit);
            indices.add(byChrom);
        }
        List<Peak> candidates = nonOverlapping(combined, p -> p.replicateQuantile, genomicOrder, flank);
        var retained = new ArrayList<Peak>();
        for (Peak p : candidates) {
            for (var idx : indices) if (overlaps(idx.get(p.chrom), p.summit, flank)) p.support++;
            if (replicates.size() == 1 || p.support >= minReplicates) retained.add(p);
        }
        quantiles(retained, true);
        return retained;
    }
}
