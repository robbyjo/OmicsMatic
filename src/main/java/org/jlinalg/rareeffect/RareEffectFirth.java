/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.rareeffect;

import java.util.Arrays;
import java.util.stream.IntStream;

/** Two-pass, fixed-null-leverage Firth estimates for the archived binary RareEffect model. */
final class RareEffectFirth {
    private RareEffectFirth() {}
    record Null(double intercept, double[] probability, double varianceSum) {}
    record Result(double[] beta, int fallbacks) {}
    private record Step(double beta, int count) {}
    private record Column(int[] rows, double[] dosage, double[] leverage) {}

    private static double logistic(double logit) {
        return 1 / (1 + Math.exp(-logit));
    }
    private static double increment(double score, double information) {
        double step = score / information;
        return Double.isNaN(step) ? 0 : Math.max(-15, Math.min(15, step));
    }
    static Null nullModel(double[] response, double[] offset) {
        double intercept = 0;
        double[] probability = Arrays.stream(offset).map(RareEffectFirth::logistic).toArray();
        double total = 0;
        for (int iteration = 1; iteration <= 200; iteration++) {
            total = 0;
            for (double p : probability) total += p * (1 - p);
            if (!(total > 0)) throw new IllegalArgumentException("Degenerate Firth intercept. Check null-model offsets.");
            double score = 0;
            for (int i = 0; i < response.length; i++) {
                double p = probability[i];
                score += response[i] - p + p * (1 - p) * (0.5 - p) / total;
            }
            double step = increment(score, total);
            intercept += step;
            for (int i = 0; i < response.length; i++) probability[i] = logistic(offset[i] + intercept);
            if (Math.abs(step) <= 1e-5 && Math.abs(score) < 1e-5) break;
        }
        total = 0;
        for (double p : probability) total += p * (1 - p);
        return new Null(intercept, probability, total);
    }

    static Result group(double[][] matrix, int[] axis, double[] y, double[] offset, Null base, double tau) {
        double[] single = new double[axis.length], joint = new double[axis.length];
        double[] conditioned = offset.clone();
        Column[] columns = new Column[axis.length];
        int[] fallbacks = {0};
        for (int j = 0; j < axis.length; j++) {
            columns[j] = column(matrix, axis[j], base);
            single[j] = coefficient(columns[j], y, offset, base, tau, fallbacks);
            for (int k = 0; k < columns[j].rows.length; k++)
                conditioned[columns[j].rows[k]] += columns[j].dosage[k] * single[j];
        }
        for (int j = 0; j < axis.length; j++) {
            var col = columns[j];
            double[] other = conditioned.clone();
            for (int k = 0; k < col.rows.length; k++) other[col.rows[k]] -= col.dosage[k] * single[j];
            joint[j] = coefficient(col, y, other, base, tau, fallbacks);
        }
        return new Result(joint, fallbacks[0]);
    }

    private static Column column(double[][] matrix, int j, Null base) {
        int[] rows = IntStream.range(0, matrix.length).filter(i -> matrix[i][j] > 0).toArray();
        double[] dosage = new double[rows.length], leverage = new double[rows.length];
        double cross = 0, square = 0;
        for (int k = 0; k < rows.length; k++) {
            double g = dosage[k] = matrix[rows[k]][j], p = base.probability[rows[k]], w = p * (1-p);
            cross += g * w;
            square += g * g * w;
        }
        double determinant = base.varianceSum * square - cross * cross;
        if (!(determinant > 0)) throw new IllegalArgumentException("Singular binary Firth genotype column; check carrier dosages.");
        for (int k = 0; k < rows.length; k++) {
            double g = dosage[k], p = base.probability[rows[k]];
            leverage[k] = p * (1-p) * (square - 2*g*cross + g*g*base.varianceSum) / determinant;
        }
        return new Column(rows, dosage, leverage);
    }

    private static double coefficient(Column col, double[] y, double[] offsets, Null base, double tau, int[] fallbacks) {
        Step raw = iterate(col, y, offsets, base, 0, 200);
        Step penalized = iterate(col, y, offsets, base, 2*tau, 50);
        if (penalized.count < 50) return penalized.beta;
        fallbacks[0]++;
        return raw.beta;
    }

    private static Step iterate(Column col, double[] y, double[] offsets, Null base, double penalty, int limit) {
        double beta = 0;
        double[] pi = Arrays.stream(col.rows).mapToDouble(i -> base.probability[i]).toArray();
        for (int iteration = 1; iteration <= limit; iteration++) {
            double score = -penalty*beta, information = penalty;
            for (int k = 0; k < col.rows.length; k++) {
                double g = col.dosage[k], p = pi[k];
                score += g * (y[col.rows[k]] - p + col.leverage[k] * (0.5-p));
                information += g*g*p*(1-p);
            }
            double step = increment(score, information);
            beta += step;
            if (Math.abs(step) <= 1e-5 && Math.abs(score) < 1e-5) return new Step(beta, iteration);
            for (int k = 0; k < col.rows.length; k++)
                pi[k] = logistic(base.intercept + offsets[col.rows[k]] + col.dosage[k]*beta);
        }
        return new Step(beta, limit);
    }
}
