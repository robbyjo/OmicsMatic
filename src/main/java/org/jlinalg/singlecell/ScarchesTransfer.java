/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.Map;
import java.util.PriorityQueue;

/** Euclidean neighbor search and scArches package-mode label probabilities on a shared latent space. */
public final class ScarchesTransfer {
    private final double[][] reference;
    private final int dimensions;

    public ScarchesTransfer(double[][] reference) {
        if (reference.length == 0 || reference[0].length == 0)
            throw new IllegalArgumentException("Reference cells and latent dimensions are required");
        dimensions = reference[0].length;
        this.reference = new double[reference.length][];
        for (int i = 0; i < reference.length; i++) {
            validate(reference[i]);
            this.reference[i] = reference[i].clone();
        }
    }

    private void validate(double[] point) {
        if (point.length != dimensions)
            throw new IllegalArgumentException("Inconsistent latent dimensions");
        for (double value : point) {
            if (!Double.isFinite(value))
                throw new IllegalArgumentException("Supply finite coordinates in the same latent space");
        }
    }

    public record Neighbor(int index, double distance) {}
    private static final Comparator<Neighbor> ORDER = Comparator.comparingDouble(Neighbor::distance)
            .thenComparingInt(Neighbor::index);
    public record Neighborhood(Neighbor[] neighbors, double[] weights, boolean boundaryTie,
            boolean zeroSpread, boolean undefinedWeights) {}
    public record Prediction(String label, double probability, double uncertainty) {}

    public Neighborhood neighbors(double[] query, int k) {
        validate(query);
        if (k < 1 || k > reference.length)
            throw new IllegalArgumentException("Choose a neighbor count between one and the reference cell count");
        // Keep the first excluded distance so ties crossing the selection boundary are visible.
        int capacity = k < reference.length ? k + 1 : k;
        var heap = new PriorityQueue<Neighbor>(capacity, ORDER.reversed());
        for (int i = 0; i < reference.length; i++) {
            double squared = 0;
            for (int j = 0; j < dimensions; j++) {
                double delta = query[j] - reference[i][j];
                squared += delta * delta;
            }
            if (!Double.isFinite(squared))
                throw new IllegalArgumentException("Squared Euclidean distance overflowed; check the latent coordinates");
            double distance = Math.sqrt(squared);
            if (heap.size() < capacity) {
                heap.add(new Neighbor(i, distance));
            } else if (distance < heap.element().distance()) {
                heap.remove();
                heap.add(new Neighbor(i, distance));
            }
        }
        Neighbor[] nearest = heap.toArray(Neighbor[]::new);
        Arrays.sort(nearest, ORDER);
        boolean tied = nearest.length > k && nearest[k].distance() == nearest[k - 1].distance();
        nearest = Arrays.copyOf(nearest, k);
        double mean = 0;
        for (Neighbor n : nearest) mean += n.distance();
        mean /= k;
        double variance = 0;
        for (Neighbor n : nearest) {
            double delta = n.distance() - mean;
            variance += delta * delta;
        }
        double sd = Math.sqrt(variance / k);
        double scale = 2.0 / sd;
        double divisor = scale * scale;
        double[] weights = new double[k];
        double sum = 0;
        for (int i = 0; i < k; i++) {
            weights[i] = Math.exp(-nearest[i].distance() / divisor);
            sum += weights[i];
        }
        for (int i = 0; i < k; i++) weights[i] /= sum;
        return new Neighborhood(nearest, weights, tied, sd == 0, !(sum > 0));
    }

    /** One annotation column in reference-row order. Null label denotes an undefined upstream vote. */
    public static Prediction predict(Neighborhood neighborhood, String[] labels, Double minProbability) {
        if (minProbability != null && !(minProbability >= 0 && minProbability <= 1))
            throw new IllegalArgumentException("Minimum probability must be between zero and one");
        Map<String, Double> probabilities = new HashMap<>();
        for (int i = 0; i < neighborhood.neighbors.length; i++) {
            String label = labels[neighborhood.neighbors[i].index()];
            if (label == null || label.isEmpty()) throw new IllegalArgumentException("An explicit reference label is required");
            probabilities.merge(label, neighborhood.weights[i], Double::sum);
        }
        String bestLabel = null;
        double best = 0;
        for (var entry : probabilities.entrySet()) {
            double p = entry.getValue();
            // NumPy sorts Unicode labels by code point before taking the first strictly larger vote.
            if (p > best || (p == best && bestLabel != null &&
                    Arrays.compare(entry.getKey().codePoints().toArray(), bestLabel.codePoints().toArray()) < 0)) {
                best = p;
                bestLabel = entry.getKey();
            }
        }
        String result = minProbability != null && best < minProbability ? "Unknown" : bestLabel;
        return new Prediction(result, best, Math.max(1.0 - best, 0));
    }
}
