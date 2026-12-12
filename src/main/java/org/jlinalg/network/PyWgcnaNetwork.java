/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.network;

import jdistlib.accelerator.CpuComputeBackend;
import org.jlinalg.internal.MatrixOps;

/** Pearson adjacency and topological overlap for prepared PyWGCNA 2.2.1 expression matrices. */
public final class PyWgcnaNetwork {
    private PyWgcnaNetwork() {}

    public enum Network { UNSIGNED, SIGNED, SIGNED_HYBRID }
    public enum Tom { UNSIGNED, SIGNED }
    public enum Denominator { MIN, MEAN }

    /** Square matrices are row-major, in input gene order. */
    public record Result(double[] adjacency, double[] overlap, double[] connectivity,
                         int undefinedGenes, long undefinedAdjacencies) {}

    public static Result calculate(double[][] expression, double power, Network network, Tom tom, Denominator denominator) {
        if (expression == null || expression.length < 2 || expression[0] == null || expression[0].length < 2) {
            throw new IllegalArgumentException("Supply at least two samples and two genes");
        }
        if (power < 0 || !Double.isFinite(power)) throw new IllegalArgumentException("Power must be finite and nonnegative");
        if (network == null || tom == null || denominator == null) throw new IllegalArgumentException("Specify network and TOM settings");
        int samples = expression.length;
        int genes = expression[0].length;
        int square = Math.multiplyExact(genes, genes);
        int cells = Math.multiplyExact(samples, genes);
        long required = Double.BYTES * ((long) cells + 3L * square + 4L * genes);
        Runtime runtime = Runtime.getRuntime();
        if (required > runtime.maxMemory() - runtime.totalMemory() + runtime.freeMemory()) {
            throw new IllegalArgumentException("Insufficient Java heap for dense gene matrices. Increase -Xmx or use a documented gene subset");
        }

        double[] means = new double[genes];
        for (double[] row : expression) {
            if (row == null || row.length != genes) throw new IllegalArgumentException("Expression rows must have equal length");
            for (int gene = 0; gene < genes; gene++) means[gene] += row[gene];
        }
        for (int gene = 0; gene < genes; gene++) means[gene] /= samples;
        double[] centered = new double[cells];
        for (int sample = 0; sample < samples; sample++) {
            for (int gene = 0; gene < genes; gene++) {
                if (Double.isFinite(means[gene])) centered[sample * genes + gene] = expression[sample][gene] - means[gene];
            }
        }

        var backend = new CpuComputeBackend();
        double[] adjacency = MatrixOps.transposeMultiply(backend, centered, samples, genes, centered, genes);
        double[] standardDeviation = new double[genes];
        int undefinedGenes = 0;
        for (int gene = 0; gene < genes; gene++) {
            standardDeviation[gene] = Math.sqrt(adjacency[gene * genes + gene] / (samples - 1));
            if (!Double.isFinite(means[gene]) || !(standardDeviation[gene] > 0) || !Double.isFinite(standardDeviation[gene])) {
                standardDeviation[gene] = Double.NaN;
                undefinedGenes++;
            }
        }
        double[] forOverlap = new double[square];
        double[] connectivity = new double[genes];
        long undefined = 0;
        for (int i = 0; i < genes; i++) {
            for (int j = i; j < genes; j++) {
                double correlation = adjacency[i * genes + j] / (samples - 1) / standardDeviation[i] / standardDeviation[j];
                correlation = Math.max(-1, Math.min(1, correlation));
                double similarity = switch (network) {
                    case UNSIGNED -> Math.abs(correlation);
                    case SIGNED -> (1 + correlation) / 2;
                    case SIGNED_HYBRID -> Math.max(0, correlation);
                };
                double weight = Math.pow(similarity, power);
                adjacency[i * genes + j] = weight;
                adjacency[j * genes + i] = weight;
                if (Double.isNaN(weight)) {
                    undefined += i == j ? 1 : 2;
                } else if (i != j) {
                    forOverlap[i * genes + j] = weight;
                    forOverlap[j * genes + i] = weight;
                }
            }
        }
        for (int i = 0; i < genes; i++) {
            for (int j = 0; j < genes; j++) connectivity[i] += forOverlap[i * genes + j];
        }
        double[] overlap = MatrixOps.multiply(backend, forOverlap, genes, genes, forOverlap, genes);
        for (int i = 0; i < genes; i++) {
            for (int j = 0; j < genes; j++) {
                int index = i * genes + j;
                double shared = denominator == Denominator.MIN ? Math.min(connectivity[i], connectivity[j])
                        : (connectivity[i] + connectivity[j]) / 2;
                double edge = forOverlap[index];
                double numerator = overlap[index] + edge;
                overlap[index] = i == j ? 1 : (tom == Tom.SIGNED ? Math.abs(numerator) : numerator)
                        / (shared + 1 - (tom == Tom.SIGNED ? Math.abs(edge) : edge));
            }
        }
        return new Result(adjacency, overlap, connectivity, undefinedGenes, undefined);
    }
}
