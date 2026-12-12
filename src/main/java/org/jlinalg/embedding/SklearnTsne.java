/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import org.jlinalg.stats.NumpyRandomState;
import org.jlinalg.stats.SklearnPca;

/**
 * Two-dimensional Euclidean Barnes-Hut t-SNE with the scikit-learn learning schedule.
 * Uses exact sparse nearest neighbors, float32 forces and NumPy-compatible random initialization.
 * The loss is measured before the last coordinate update, as in sklearn.manifold.TSNE.
 */
public final class SklearnTsne {
    private SklearnTsne() {}
    public record Result(double[][] coordinates, double klDivergence, int iterationIndex, String stopReason, int neighbors) {}

    public static double[][] randomInitialization(int samples, long seed) {
        if (samples < 1) throw new IllegalArgumentException("Provide at least one sample");
        var rng = new NumpyRandomState(seed);
        double[][] coords = new double[samples][2];
        for (double[] row : coords) {
            row[0] = (float) rng.normal() * 1e-4f;
            row[1] = (float) rng.normal() * 1e-4f;
        }
        return coords;
    }

    public static double[][] pcaInitialization(double[][] data) {
        return pcaInitialization(data, SklearnPca.Orientation.FEATURE, true);
    }

    /** Full-SVD principal axes; select sign convention and scaling for the upstream release. */
    public static double[][] pcaInitialization(double[][] data, SklearnPca.Orientation orientation, boolean rescale) {
        double[][] scores = SklearnPca.fit(data, 2, null, orientation).scores();
        for (double[] row : scores) {
            row[0] = (float) row[0];
            row[1] = (float) row[1];
        }
        if (rescale) {
            int n = scores.length;
            float[] pc = new float[n];
            for (int i = 0; i < n; i++) pc[i] = (float) scores[i][0];
            float mean = sum(pc, 0, n) / n;
            for (int i = 0; i < n; i++) {
                float d = pc[i] - mean;
                pc[i] = d * d;
            }
            float sd = (float) Math.sqrt(sum(pc, 0, n) / n);
            if (!(sd > 0) || !Float.isFinite(sd))
                throw new IllegalArgumentException("PC1 has no finite positive float32 standard deviation; choose random initialization");
            for (double[] row : scores) {
                row[0] = ((float) row[0] / sd) * 1e-4f;
                row[1] = ((float) row[1] / sd) * 1e-4f;
            }
        }
        return scores;
    }

    // NumPy's float32 one-dimensional sum groups eight partial sums in each block.
    private static float sum(float[] x, int start, int length) {
        if (length < 8) {
            float result = 0;
            for (int i = start; i < start + length; i++) result += x[i];
            return result;
        }
        if (length <= 128) {
            float[] lane = Arrays.copyOfRange(x, start, start + 8);
            int complete = length - length % 8;
            for (int i = 8; i < complete; i += 8)
                for (int j = 0; j < 8; j++) lane[j] += x[start + i + j];
            float result = ((lane[0] + lane[1]) + (lane[2] + lane[3])) + ((lane[4] + lane[5]) + (lane[6] + lane[7]));
            for (int i = complete; i < length; i++) result += x[start + i];
            return result;
        }
        int half = (length / 2) & ~7;
        return sum(x, start, half) + sum(x, start + half, length - half);
    }

    /** The explicit initial coordinates permit a controlled cross-runtime optimizer comparison. */
    public static Result fit(double[][] data, double[][] initial, double perplexity, int maxIterations,
                             double learningRate, double earlyExaggeration, double angle) {
        if (data == null || data.length < 2 || data[0] == null || data[0].length < 1)
            throw new IllegalArgumentException("Provide at least two samples and one feature");
        int n = data.length, dimensions = data[0].length;
        for (double[] row : data) {
            if (row == null || row.length != dimensions) throw new IllegalArgumentException("Input feature counts differ");
            for (double value : row) if (!Double.isFinite(value)) throw new IllegalArgumentException("Provide finite input features");
        }
        if (!(perplexity > 0 && perplexity < n) || maxIterations < 250)
            throw new IllegalArgumentException("Perplexity must be positive and smaller than sample count; use at least 250 iterations");
        if (!(learningRate > 0) || !Float.isFinite((float) learningRate) || !(earlyExaggeration >= 1)
                || !Float.isFinite((float) earlyExaggeration) || !(angle >= 0 && angle <= 1))
            throw new IllegalArgumentException("Choose a positive finite learning rate, finite exaggeration >= 1 and angle in [0,1]");
        if (initial == null || initial.length != n) throw new IllegalArgumentException("Provide one initialization row per sample");
        float[] positions = new float[2 * n];
        for (int i = 0; i < n; i++) {
            if (initial[i] == null || initial[i].length != 2) throw new IllegalArgumentException("Provide two initial coordinates per sample");
            for (int d = 0; d < 2; d++) {
                float value = (float) initial[i][d];
                if (!Float.isFinite(value)) throw new IllegalArgumentException("Initial coordinates must be finite in float32");
                positions[2 * i + d] = value;
            }
        }
        TsneAffinities affinities = TsneAffinities.from(data, perplexity);
        var tree = new TsneQuadTree();
        float[][] weights = new float[n][];
        for (int i = 0; i < n; i++) weights[i] = new float[affinities.weights()[i].length];
        setWeights(weights, affinities.weights(), earlyExaggeration);
        Phase early = descend(positions, affinities.columns(), weights, tree, (float) angle, (float) learningRate,
                              0, 250, 0.5f, 250);
        setWeights(weights, affinities.weights(), 1);
        Phase last = descend(positions, affinities.columns(), weights, tree, (float) angle, (float) learningRate,
                             early.index + 1, maxIterations, 0.8f, 300);
        double[][] coordinates = new double[n][2];
        for (int i = 0; i < n; i++) {
            coordinates[i][0] = positions[2 * i];
            coordinates[i][1] = positions[2 * i + 1];
        }
        return new Result(coordinates, last.loss, last.index, last.reason, affinities.neighbors());
    }

    private static void setWeights(float[][] target, double[][] original, double scale) {
        for (int i = 0; i < target.length; i++)
            for (int j = 0; j < target[i].length; j++) target[i][j] = (float) (original[i][j] * scale);
    }

    private record Phase(int index, double loss, String reason) {}

    private static Phase descend(float[] positions, int[][] columns, float[][] weights, TsneQuadTree tree,
                                 float angle, float rate, int start, int end, float momentum, int patience) {
        // A 250-step run without early stopping has an empty second phase in sklearn.
        if (start >= end) return new Phase(start, Double.MAX_VALUE, "empty-final-phase");
        float[] update = new float[positions.length], gains = new float[positions.length];
        float[] negative = new float[positions.length], grad = new float[positions.length];
        Arrays.fill(gains, 1);
        double best = Double.MAX_VALUE, loss = Double.MAX_VALUE;
        int lastImproved = start;
        for (int iter = start; iter < end; iter++) {
            boolean check = (iter + 1) % 50 == 0;
            loss = evaluate(positions, columns, weights, tree, angle, negative, grad, check || iter + 1 == end);
            double normSquared = 0;
            for (int d = 0; d < grad.length; d++) {
                float gain = update[d] * grad[d] < 0 ? gains[d] + 0.2f : gains[d] * 0.8f;
                gains[d] = Math.max(0.01f, gain);
                float g = gains[d] * grad[d];
                update[d] = momentum * update[d] - rate * g;
                positions[d] += update[d];
                if (!Float.isFinite(positions[d])) throw new ArithmeticException("t-SNE coordinates diverged; reduce the learning rate");
                if (check) normSquared += (double) g * g;
            }
            if (check) {
                if (loss < best) { best = loss; lastImproved = iter; }
                else if (iter - lastImproved > patience) return new Phase(iter, loss, "no-progress");
                if (Math.sqrt(normSquared) <= 1e-7) return new Phase(iter, loss, "gradient-norm");
            }
        }
        return new Phase(end - 1, loss, "iteration-limit");
    }

    /** Returns the float32 KL loss at the supplied coordinates and writes its gradient. */
    static double evaluate(float[] p, int[][] columns, float[][] weights, TsneQuadTree tree, float angle,
                           float[] negative, float[] gradient, boolean cost) {
        double z = tree.repulsion(p, angle, negative);
        float loss = 0;
        for (int i = 0; i < columns.length; i++) {
            float x = p[2 * i], y = p[2 * i + 1], forceX = 0, forceY = 0;
            int[] neighbors = columns[i];
            float[] row = weights[i];
            for (int k = 0; k < neighbors.length; k++) {
                int j = 2 * neighbors[k];
                float dx = x - p[j], dy = y - p[j + 1];
                float squared = dx * dx + dy * dy;
                float q = 1f / (1f + squared), pij = row[k];
                float attraction = pij * q;
                forceX += attraction * dx;
                forceY += attraction * dy;
                if (cost) {
                    float normalized = (float) (q / z);
                    loss = (float) (loss + pij * Math.log(Math.max(pij, Float.MIN_NORMAL) / Math.max(normalized, Float.MIN_NORMAL)));
                }
            }
            gradient[2 * i] = 4f * (float) (forceX - negative[2 * i] / z);
            gradient[2 * i + 1] = 4f * (float) (forceY - negative[2 * i + 1] / z);
        }
        return cost ? loss : Double.NaN;
    }
}
