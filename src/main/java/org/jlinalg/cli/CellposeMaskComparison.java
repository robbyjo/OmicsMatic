/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Instance-level overlap on two co-registered 2D label planes. Zero is background. */
final class CellposeMaskComparison {
    private record Pair(long reference, long prediction, long intersection, long union) {
        double iou() { return (double) intersection / union; }
    }

    private final NavigableMap<Long, Long> referenceAreas = new TreeMap<>();
    private final NavigableMap<Long, Long> predictionAreas = new TreeMap<>();
    private final NavigableMap<Long, NavigableMap<Long, Long>> intersections = new TreeMap<>();

    static void compare(CellProfilerTiff reference, CellProfilerTiff prediction, List<Double> thresholds,
                        Path output, List<String> warnings) throws IOException {
        if (reference.width() != prediction.width() || reference.height() != prediction.height())
            throw new IOException("Reference and prediction dimensions differ. Supply masks on the same pixel grid");
        var data = new CellposeMaskComparison();
        double[] ref = new double[reference.width()];
        double[] pred = new double[ref.length];
        for (int y = 0; y < reference.height(); y++) {
            reference.sampleRow(y, ref);
            prediction.sampleRow(y, pred);
            int start = 0;
            while (start < ref.length) {
                long a = label(ref[start], start, y), b = label(pred[start], start, y);
                int end = start + 1;
                while (end < ref.length && ref[end] == a && pred[end] == b) end++;
                data.add(a, b, end - start);
                start = end;
            }
        }
        data.write(output, thresholds, warnings);
    }

    static long label(double value, int x, int y) throws IOException {
        if (!Double.isFinite(value) || value < 0 || value > 0xffffffffL || value != Math.rint(value))
            throw new IOException("Expected a nonnegative integer label at pixel (" + x + ", " + y + ")");
        return (long) value;
    }

    private void add(long a, long b, long pixels) {
        if (a != 0) referenceAreas.merge(a, pixels, Long::sum);
        if (b != 0) predictionAreas.merge(b, pixels, Long::sum);
        if (a != 0 && b != 0)
            intersections.computeIfAbsent(a, unused -> new TreeMap<>()).merge(b, pixels, Long::sum);
    }

    private void write(Path dir, List<Double> thresholds, List<String> warnings) throws IOException {
        Map<Long, List<Pair>> graph = new TreeMap<>();
        Map<Long, Pair> bestReference = new HashMap<>(), bestPrediction = new HashMap<>();
        try (var overlaps = VariantScoreAnalysis.output(dir, "overlaps.tsv", "reference_label",
                "prediction_label", "intersection_pixels", "union_pixels", "iou")) {
            for (var entry : intersections.entrySet()) {
                long ref = entry.getKey();
                var neighbors = new ArrayList<Pair>();
                for (var counts : entry.getValue().entrySet()) {
                    long pred = counts.getKey(), shared = counts.getValue();
                    var pair = new Pair(ref, pred, shared, referenceAreas.get(ref) + predictionAreas.get(pred) - shared);
                    neighbors.add(pair);
                    // The sorted label iteration breaks equal-IoU ties by the smaller partner ID.
                    bestReference.merge(ref, pair, CellposeMaskComparison::best);
                    bestPrediction.merge(pred, pair, CellposeMaskComparison::best);
                    overlaps.printRecord(ref, pred, shared, pair.union(), pair.iou());
                }
                neighbors.sort(Comparator.comparingDouble(Pair::iou).reversed().thenComparingLong(Pair::prediction));
                graph.put(ref, neighbors);
            }
        }
        try (var objects = VariantScoreAnalysis.output(dir, "objects.tsv", "mask", "label", "area_pixels",
                "highest_overlap_partner", "highest_iou")) {
            for (var e : referenceAreas.entrySet()) {
                Pair p = bestReference.get(e.getKey());
                objects.printRecord("reference", e.getKey(), e.getValue(), p == null ? 0 : p.prediction(), p == null ? 0 : p.iou());
            }
            for (var e : predictionAreas.entrySet()) {
                Pair p = bestPrediction.get(e.getKey());
                objects.printRecord("prediction", e.getKey(), e.getValue(), p == null ? 0 : p.reference(), p == null ? 0 : p.iou());
            }
        }
        if (referenceAreas.isEmpty() && predictionAreas.isEmpty())
            warnings.add("Both planes contain only background. Average precision is undefined. Verify the input planes.");
        try (var scores = VariantScoreAnalysis.output(dir, "scores.tsv", "iou_threshold", "reference_objects",
                "predicted_objects", "tp", "fp", "fn", "average_precision");
             var pairs = VariantScoreAnalysis.output(dir, "matches.tsv", "iou_threshold", "reference_label",
                     "prediction_label", "intersection_pixels", "union_pixels", "iou")) {
            for (double threshold : thresholds) {
                List<Pair> matching = matching(graph, threshold);
                int tp = matching.size(), fp = predictionAreas.size() - tp, fn = referenceAreas.size() - tp;
                long denominator = (long) tp + fp + fn;
                scores.printRecord(threshold, referenceAreas.size(), predictionAreas.size(), tp, fp, fn,
                        denominator == 0 ? Double.NaN : (double) tp / denominator);
                for (Pair p : matching)
                    pairs.printRecord(threshold, p.reference(), p.prediction(), p.intersection(), p.union(), p.iou());
            }
        }
    }

    private static Pair best(Pair previous, Pair next) { return next.iou() > previous.iou() ? next : previous; }

    /** The upstream AP counts a maximum-cardinality matching above each IoU threshold.
     * Prefer higher-IoU edges locally and expose every overlap for inspection of tied pairs. */
    private static List<Pair> matching(Map<Long, List<Pair>> graph, double threshold) {
        Map<Long, Pair> byPrediction = new HashMap<>();
        NavigableMap<Long, Pair> byReference = new TreeMap<>();
        for (var entry : graph.entrySet()) {
            if (entry.getValue().get(0).iou() < threshold) continue;
            Pair direct = null;
            for (Pair p : entry.getValue()) {
                if (p.iou() < threshold) break;
                if (!byPrediction.containsKey(p.prediction())) { direct = p; break; }
            }
            if (direct != null) {
                byReference.put(direct.reference(), direct);
                byPrediction.put(direct.prediction(), direct);
                continue;
            }
            // An alternating path can increase the count when overlaps are ambiguous.
            var via = new HashMap<Long, Pair>();
            var pending = new ArrayDeque<Long>();
            pending.add(entry.getKey());
            Pair free = null;
            while (free == null && !pending.isEmpty()) {
                for (Pair p : graph.get(pending.remove())) {
                    if (p.iou() < threshold) break;
                    if (via.putIfAbsent(p.prediction(), p) != null) continue;
                    Pair occupied = byPrediction.get(p.prediction());
                    if (occupied == null) { free = p; break; }
                    pending.add(occupied.reference());
                }
            }
            while (free != null) {
                Pair previous = byReference.put(free.reference(), free);
                byPrediction.put(free.prediction(), free);
                free = previous == null ? null : via.get(previous.prediction());
            }
        }
        return List.copyOf(byReference.values());
    }
}
