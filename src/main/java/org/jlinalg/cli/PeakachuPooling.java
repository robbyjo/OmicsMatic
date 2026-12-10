/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Representative pixels from the anchor and density rules in Peakachu 2.3. */
final class PeakachuPooling {
    record Pixel(int x, int y) {}
    record Score(double probability, double signal) {}
    private record Anchor(int summit, int left, int right) {}
    private record Pair(Anchor first, Anchor second) {}
    private PeakachuPooling() {}

    static List<Pixel> pool(Map<Pixel, Score> scores) {
        if (scores.isEmpty()) return List.of();
        Comparator<Pixel> ranked = Comparator.comparingDouble((Pixel p) -> scores.get(p).signal() + 0.0)
                .thenComparingInt(Pixel::x).thenComparingInt(Pixel::y).reversed();
        Map<Integer, Integer> first = new HashMap<>();
        Map<Integer, Integer> second = new HashMap<>();
        for (Pixel p : scores.keySet()) {
            first.merge(p.x, 1, Integer::sum);
            second.merge(p.y, 1, Integer::sum);
        }
        Set<Anchor> xAnchors = anchors(first);
        Set<Anchor> yAnchors = anchors(second);
        Map<Integer, List<Anchor>> xBins = byBin(xAnchors);
        Map<Integer, List<Anchor>> yBins = byBin(yAnchors);
        Map<Pair, List<Pixel>> groups = new HashMap<>();
        for (Pixel p : scores.keySet()) {
            for (Anchor a : xBins.getOrDefault(p.x, List.of())) {
                for (Anchor b : yBins.getOrDefault(p.y, List.of())) {
                    groups.computeIfAbsent(new Pair(a, b), ignored -> new ArrayList<>()).add(p);
                }
            }
        }
        List<Pixel> representatives = new ArrayList<>();
        Set<Pixel> visited = new HashSet<>();
        for (List<Pixel> group : groups.values()) cluster(group, ranked, visited, representatives);
        List<Pixel> remaining = new ArrayList<>();
        for (Pixel p : scores.keySet()) if (!visited.contains(p)) remaining.add(p);
        cluster(remaining, ranked, visited, representatives);
        Set<Integer> xSummits = new HashSet<>();
        Set<Integer> ySummits = new HashSet<>();
        for (Anchor a : xAnchors) xSummits.add(a.summit);
        for (Anchor a : yAnchors) ySummits.add(a.summit);
        for (Pixel p : remaining) {
            if (!visited.contains(p) && (xSummits.contains(p.x) || ySummits.contains(p.y))) representatives.add(p);
        }
        // The original skips its second pass when fewer than two first-pass entries survive.
        if (representatives.size() < 2) return List.of();
        representatives.sort(ranked);
        Set<Pixel> pending = new HashSet<>(representatives);
        List<Pixel> calls = new ArrayList<>();
        for (Pixel p : representatives) {
            if (pending.contains(p)) {
                component(p, pending, 3);
                calls.add(p);
            }
        }
        return calls;
    }

    private static Map<Integer, List<Anchor>> byBin(Set<Anchor> anchors) {
        Map<Integer, List<Anchor>> bins = new HashMap<>();
        for (Anchor a : anchors) {
            for (int i = a.left; i <= a.right; i++) bins.computeIfAbsent(i, ignored -> new ArrayList<>()).add(a);
        }
        return bins;
    }

    private static Set<Anchor> anchors(Map<Integer, Integer> counts) {
        List<Integer> bins = counts.keySet().stream().sorted().toList();
        int min = bins.get(0);
        int max = bins.get(bins.size() - 1);
        List<Integer> peaks = new ArrayList<>();
        for (int i = 0; i < bins.size(); i++) {
            int left = bins.get(i);
            int right = left;
            int height = counts.get(left);
            while (i + 1 < bins.size() && bins.get(i + 1) == right + 1 && counts.get(right + 1) == height) {
                right = bins.get(++i);
            }
            // Distinct local maxima are at least two bins apart. Plateau midpoints round down.
            if (height >= 3 && left > min && right < max && counts.getOrDefault(left - 1, 0) < height
                    && counts.getOrDefault(right + 1, 0) < height) peaks.add(left + (right - left) / 2);
        }
        peaks.sort(Comparator.comparingInt((Integer p) -> counts.get(p)).thenComparingInt(p -> p).reversed());
        Set<Anchor> result = new HashSet<>();
        Map<Integer, Anchor> occupied = new HashMap<>();
        for (int peak : peaks) {
            int lo = Math.max(min, peak - 2);
            int hi = Math.min(max, peak + 2);
            int height = counts.get(peak);
            int leftBase = height;
            int rightBase = height;
            for (int i = peak - 1; i >= lo && counts.getOrDefault(i, 0) <= height; i--)
                leftBase = Math.min(leftBase, counts.getOrDefault(i, 0));
            for (int i = peak + 1; i <= hi && counts.getOrDefault(i, 0) <= height; i++)
                rightBase = Math.min(rightBase, counts.getOrDefault(i, 0));
            int level = Math.max(leftBase, rightBase);
            int left = widthBoundary(counts, peak, lo, level, -1, min);
            int right = widthBoundary(counts, peak, hi, level, 1, min);
            Anchor merged = new Anchor(peak, left, right);
            for (int i = left; i <= right; i++) {
                Anchor previous = occupied.get(i);
                if (previous != null) {
                    if (!result.remove(previous)) throw new IllegalArgumentException("Inconsistent overlapping anchor records");
                    merged = new Anchor(previous.summit, Math.min(left, previous.left), Math.max(right, previous.right));
                    break;
                }
            }
            result.add(merged);
            for (int i = merged.left; i <= merged.right; i++) occupied.put(i, merged);
        }
        return result;
    }

    private static int widthBoundary(Map<Integer, Integer> counts, int peak, int limit, int level, int step, int origin) {
        int i = peak;
        while (i != limit && counts.getOrDefault(i, 0) > level) i += step;
        int value = counts.getOrDefault(i, 0);
        double offset = i - origin;
        if (value < level) {
            double fraction = (double) (level - value) / (counts.getOrDefault(i - step, 0) - value);
            offset -= step * fraction;
        }
        // SciPy returns positions relative to the signal array. Round before adding the genomic origin.
        return origin + (int) Math.rint(offset);
    }

    // With min_samples=2, DBSCAN clusters distinct pixels by connected components;
    // a point with no other neighbor is noise.
    private static List<Pixel> component(Pixel seed, Set<Pixel> unseen, int radius) {
        var component = new ArrayList<Pixel>();
        var queue = new ArrayDeque<Pixel>();
        unseen.remove(seed);
        queue.add(seed);
        while (!queue.isEmpty()) {
            Pixel at = queue.remove();
            component.add(at);
            for (int dx = -radius; dx <= radius; dx++) {
                for (int dy = -radius; dy <= radius; dy++) {
                    if (dx * dx + dy * dy > radius * radius) continue;
                    Pixel next = new Pixel(at.x + dx, at.y + dy);
                    if (unseen.remove(next)) queue.add(next);
                }
            }
        }
        return component;
    }

    private static void cluster(List<Pixel> group, Comparator<Pixel> ranked, Set<Pixel> visited,
                                List<Pixel> representatives) {
        if (group.size() < 2) return;
        Set<Pixel> unseen = new HashSet<>(group);
        for (Pixel initial : group) {
            if (!unseen.contains(initial)) continue;
            List<Pixel> connected = component(initial, unseen, 2);
            if (connected.size() < 2) continue;
            connected.sort(ranked);
            Set<Pixel> available = new HashSet<>(connected);
            for (Pixel seed : connected) {
                if (!available.contains(seed)) continue;
                // The source counts the seed once on initialization and again on its first pass.
                List<Pixel> members = new ArrayList<>();
                members.add(seed);
                Pixel center = seed;
                double radius = 2;
                List<Pixel> candidates = new ArrayList<>(available);
                while (!candidates.isEmpty()) {
                    List<Pixel> outside = new ArrayList<>();
                    for (Pixel p : candidates) {
                        if (distance(p, center) <= radius) members.add(p);
                        else outside.add(p);
                    }
                    if (outside.size() == candidates.size()) break;
                    long sumX = 0;
                    long sumY = 0;
                    for (Pixel p : members) {
                        sumX += p.x;
                        sumY += p.y;
                    }
                    center = new Pixel((int) Math.rint((double) sumX / members.size()),
                            (int) Math.rint((double) sumY / members.size()));
                    double farthest = 0;
                    for (Pixel p : members) farthest = Math.max(farthest, distance(p, center));
                    radius = Math.rint(farthest) + 2;
                    candidates = outside;
                }
                available.removeAll(members);
                visited.addAll(members);
                representatives.add(seed);
            }
        }
    }

    private static double distance(Pixel a, Pixel b) {
        double dx = (double) a.x - b.x;
        double dy = (double) a.y - b.y;
        return Math.sqrt(dx * dx + dy * dy);
    }
}
