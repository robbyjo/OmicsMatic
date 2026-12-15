/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;

/** SAFE and iSAFE on phased haplotypes. Rows are polarized, segregating sites in input order. */
final class IsafeScore {
    private IsafeScore() {}

    record SafeRow(int marker, double score, int rank, double phi, double kappa, double frequency) {}
    record Row(int marker, double score, double frequency, int tier) {}
    record Integrated(List<Row> rows, int[] leaders, double[][] psi, double[] weights, boolean zeroWeight) {}

    private static int[] carrierCounts(byte[][] alleles) {
        if (alleles == null || alleles.length < 2 || alleles[0] == null || alleles[0].length < 2)
            throw new IllegalArgumentException("Supply at least two segregating sites and two phased haplotypes");
        int[] counts = new int[alleles.length];
        int samples = alleles[0].length;
        for (int site = 0; site < alleles.length; site++) {
            byte[] calls = alleles[site];
            if (calls == null || calls.length != samples)
                throw new IllegalArgumentException("Inconsistent haplotype count at marker " + (site + 1));
            for (byte call : calls) {
                if (call != 0 && call != 1)
                    throw new IllegalArgumentException("Expected polarized binary haplotypes at marker " + (site + 1));
                counts[site] += call;
            }
            if (counts[site] == 0 || counts[site] == samples)
                throw new IllegalArgumentException("Remove monomorphic marker " + (site + 1) + " before scoring");
        }
        return counts;
    }

    /** Equal HAF values define classes, including the zero-HAF class. */
    private static final class Window {
        final long[] haf;
        final int[] group;
        final int[] seen;
        final long total;
        int epoch;

        Window(byte[][] alleles, int[] counts, int start, int end) {
            int samples = alleles[0].length;
            haf = new long[samples];
            // Reordering the integer sums avoids a samples-by-samples similarity matrix.
            for (int site = start; site < end; site++) {
                byte[] row = alleles[site];
                for (int sample = 0; sample < samples; sample++)
                    if (row[sample] == 1) haf[sample] += counts[site];
            }
            long sum = 0;
            var classes = new HashMap<Long, Integer>();
            group = new int[samples];
            for (int sample = 0; sample < samples; sample++) {
                sum += haf[sample];
                group[sample] = classes.computeIfAbsent(haf[sample], unused -> classes.size());
            }
            total = sum;
            seen = new int[classes.size()];
        }

        Evidence evidence(byte[] variant) {
            // A changing stamp avoids reallocating or clearing the class set for every marker.
            if (epoch == Integer.MAX_VALUE) {
                Arrays.fill(seen, 0);
                epoch = 0;
            }
            epoch++;
            long carrierSum = 0;
            int distinct = 0;
            for (int sample = 0; sample < variant.length; sample++) {
                if (variant[sample] == 0) continue;
                carrierSum += haf[sample];
                int type = group[sample];
                if (seen[type] != epoch) {
                    distinct++;
                    seen[type] = epoch;
                }
            }
            return new Evidence((double) carrierSum / total, (double) distinct / seen.length);
        }
    }

    private record Evidence(double phi, double kappa) {
        double scaledDifference(double proportion) {
            double variance = proportion * (1.0 - proportion);
            return (phi - kappa) / (variance == 0.0 ? 1.0 : Math.sqrt(variance));
        }
    }

    private static SafeRow[] localScores(byte[][] variants, int[] counts, int start, int end, Window window) {
        int n = end - start;
        Evidence[] evidence = new Evidence[n];
        double[] frequencies = new double[n];
        double[] first = new double[n];
        int best = 0;
        for (int i = 0; i < n; i++) {
            int site = start + i;
            frequencies[i] = (double) counts[site] / variants[site].length;
            // All carriers at a site inside this window have positive HAF.
            evidence[i] = window.evidence(variants[site]);
            first[i] = evidence[i].scaledDifference(evidence[i].kappa());
            if (first[i] > first[best]) best = i;
        }
        double mixing = frequencies[best]; // First maximum, as in numpy.argmax.
        double[] scores = new double[n];
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) {
            scores[i] = first[i] * (1.0 - mixing) + evidence[i].scaledDifference(frequencies[i]) * mixing;
            order[i] = i;
        }
        Arrays.sort(order, Comparator.comparingDouble((Integer i) -> scores[i]).reversed());
        SafeRow[] sorted = new SafeRow[n];
        int rank = 1;
        for (int i = 0; i < n; i++) {
            int locus = order[i];
            if (i > 0 && scores[locus] != scores[order[i - 1]]) rank = i + 1;
            sorted[i] = new SafeRow(start + locus, scores[locus], rank, evidence[locus].phi(),
                    evidence[locus].kappa(), frequencies[locus]);
        }
        return sorted;
    }

    static List<SafeRow> safe(byte[][] variants) {
        int[] counts = carrierCounts(variants);
        Window all = new Window(variants, counts, 0, variants.length);
        SafeRow[] scores = localScores(variants, counts, 0, variants.length, all);
        Arrays.sort(scores, Comparator.comparingInt(SafeRow::marker));
        return List.of(scores);
    }

    static Integrated integrated(byte[][] variants, int windowSize, int step, int topK, int maxRank,
                                 double maxFrequency) {
        int[] counts = carrierCounts(variants);
        if (windowSize < 2 || step < 1 || step > windowSize)
            throw new IllegalArgumentException("Supply a window of at least two polymorphic sites and a positive step no larger than the window");
        if (variants.length <= windowSize)
            throw new IllegalArgumentException("iSAFE needs more polymorphic sites than the window: the original omits the end-aligned window. Use SAFE or a smaller window");

        int[] tiers = new int[variants.length];
        var windows = new ArrayList<Window>();
        for (long offset = 0; offset < (long) variants.length - windowSize; offset += step) {
            int start = (int) offset;
            Window window = new Window(variants, counts, start, start + windowSize);
            windows.add(window);
            SafeRow[] ordered = localScores(variants, counts, start, start + windowSize, window);
            for (int i = 0; i < Math.min(ordered.length, Math.max(topK, maxRank)); i++) {
                int marker = ordered[i].marker();
                if (i < topK) tiers[marker] = 1;
                else if (tiers[marker] == 0) tiers[marker] = 2;
            }
        }

        int leaderCount = 0;
        for (int tier : tiers) if (tier == 1) leaderCount++;
        int[] leaders = new int[leaderCount];
        double[][] psi = new double[leaderCount][];
        double[] weights = new double[windows.size()];
        int leader = 0;
        double mass = 0;
        for (int locus = 0; locus < tiers.length; locus++) {
            if (tiers[locus] != 1) continue;
            leaders[leader] = locus;
            double[] row = support(variants[locus], counts[locus], windows);
            psi[leader++] = row;
            for (int w = 0; w < weights.length; w++) {
                weights[w] += row[w];
                mass += row[w];
            }
        }
        // Upstream division by zero produces an undefined score for each retained candidate.
        for (int w = 0; w < weights.length; w++) weights[w] /= mass;
        var rows = new ArrayList<Row>();
        leader = 0;
        for (int locus = 0; locus < tiers.length; locus++) {
            if (tiers[locus] == 0) continue;
            double[] stored = tiers[locus] == 1 ? psi[leader++] : null;
            double freq = (double) counts[locus] / variants[locus].length;
            if (!(freq < maxFrequency)) continue;
            double[] row = stored == null ? support(variants[locus], counts[locus], windows) : stored;
            double integrated = 0;
            for (int w = 0; w < weights.length; w++) integrated += row[w] * weights[w];
            rows.add(new Row(locus, integrated, freq, tiers[locus]));
        }
        return new Integrated(List.copyOf(rows), leaders, psi, weights, mass == 0.0);
    }

    private static double[] support(byte[] marker, int count, List<Window> windows) {
        double frequency = (double) count / marker.length;
        double[] result = new double[windows.size()];
        for (int w = 0; w < result.length; w++) {
            // An out-of-window carrier with HAF zero counts as a class in the iSAFE kernel.
            result[w] = Math.max(0.0, windows.get(w).evidence(marker).scaledDifference(frequency));
        }
        return result;
    }
}
