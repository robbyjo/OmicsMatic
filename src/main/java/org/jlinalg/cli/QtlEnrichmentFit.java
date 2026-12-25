/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.List;
import jdistlib.Normal;

/** P234 Figure S12, calculate_enrichment_with_covariates at pcqtls 60f0d295. */
final class QtlEnrichmentFit {
    record Input(boolean high, int genes, double response) {}
    record Result(String reason, int high, int low, int highPos, int highNeg, int lowPos, int lowNeg,
                  double minimum, double beta, double se, double odds, double lower, double upper, double p) {}

    private static final double NA = Double.NaN;
    private static final String SINGULAR = "error_Singular matrix";
    private static final int MAX_ITERATIONS = 35;
    private static final double TOLERANCE = 1e-8;
    private static final double Z975 = Normal.quantile(0.975, 0, 1, true, false);

    private QtlEnrichmentFit() {}

    private static final class Group {
        int n, pos, neg;
        int min = Integer.MAX_VALUE, max = Integer.MIN_VALUE;

        void add(Input row) {
            n++;
            if (row.response == 1) pos++;
            if (row.response == 0) neg++;
            min = Math.min(min, row.genes);
            max = Math.max(max, row.genes);
        }
    }

    private static Result skip(String reason, Group h, Group l, double minimum) {
        return new Result(reason, h.n, l.n, h.pos, h.neg, l.pos, l.neg,
                minimum, NA, NA, NA, NA, NA, NA);
    }

    static Result fit(List<Input> rows) {
        Group h = new Group(), l = new Group();
        boolean invalid = false;
        for (Input row : rows) {
            if (Double.isNaN(row.response)) continue;
            invalid |= row.response < 0 || row.response > 1;
            (row.high ? h : l).add(row);
        }
        if (invalid) return skip("error_endog must be in the unit interval.", h, l, NA);
        if (h.n + l.n == 0) return skip("no_data", h, l, NA);
        if (h.n < 10 || l.n < 10)
            return skip("small_groups_clusters_" + h.n + "_null_" + l.n, h, l, NA);

        // Only exact 0/1 values enter the cell counts. Fractions still enter both
        // group sizes, the denominator and the unpenalized logistic score.
        double minimum = (double) Math.min(h.n, l.n) * Math.min(h.pos + l.pos, h.neg + l.neg) / (h.n + l.n);
        if (minimum < 5) {
            String value = new BigDecimal(minimum).setScale(2, RoundingMode.HALF_EVEN).toPlainString();
            return skip("low_expected_freq_" + value, h, l, minimum);
        }
        if (h.pos == 0 || h.neg == 0 || l.pos == 0 || l.neg == 0)
            return skip("complete_separation", h, l, minimum);

        // sm.add_constant skips the intercept for an existing nonzero constant.
        // A different constant in each group instead confounds the group effect.
        boolean adjust = h.min != h.max || l.min != l.max;
        if (!adjust && (h.min != l.min || h.min == 0)) return skip(SINGULAR, h, l, minimum);
        double origin = l.min;
        double intercept = 0, beta = 0, slope = 0;
        boolean converged = false;
        for (int iteration = 0; iteration < MAX_ITERATIONS; iteration++) {
            Terms high = new Terms(), low = new Terms();
            for (Input row : rows) {
                if (Double.isNaN(row.response)) continue;
                double x = row.genes - origin;
                double eta = intercept + (row.high ? beta : 0) + slope * x;
                (row.high ? high : low).add(x, eta, row.response);
            }
            // Eliminate the two group intercepts from the Newton equations.
            double information = high.ss + low.ss;
            if (!(high.weight > 0 && low.weight > 0) || (adjust && !(information > 0)))
                return skip(SINGULAR, h, l, minimum);
            double difference = high.mean - low.mean;
            if (converged) {
                // Observed information at the final parameters, without dispersion scaling.
                double variance = 1 / high.weight + 1 / low.weight
                        + (adjust ? difference * difference / information : 0);
                double se = Math.sqrt(variance);
                double odds = Math.exp(beta), lower = Math.exp(beta - Z975 * se), upper = Math.exp(beta + Z975 * se);
                double p = 2 * Normal.cumulative(-Math.abs(beta / se), 0, 1, true, false);
                if (!(lower > 0 && Double.isFinite(upper) && Double.isFinite(p)))
                    return skip("no_convergence", h, l, minimum);
                return new Result("success", h.n, l.n, h.pos, h.neg, l.pos, l.neg,
                        minimum, beta, se, odds, lower, upper, p);
            }
            double ds = adjust ? (high.centeredScore() + low.centeredScore()) / information : 0;
            double db = high.score / high.weight - low.score / low.weight - difference * ds;
            double da = low.score / low.weight - low.mean * ds;
            intercept += da;
            beta += db;
            slope += ds;
            // Apply the stopping test in the original design's coordinates.
            double interceptStep = adjust ? da - origin * ds : da / origin;
            converged = Math.abs(ds) <= TOLERANCE && Math.abs(db) <= TOLERANCE
                    && Math.abs(interceptStep) <= TOLERANCE;
        }
        return skip("no_convergence", h, l, minimum);
    }

    private static final class Terms {
        double weight, mean, ss, score, geneScore;

        void add(double x, double eta, double response) {
            double e = Math.exp(-Math.abs(eta));
            double tail = e / (1 + e);
            double residual = eta < 0 ? response - tail : (response - 1) + tail;
            score += residual;
            geneScore += x * residual;
            double w = tail / (1 + e);
            if (w == 0) return;
            weight += w;
            double delta = x - mean;
            mean += delta * (w / weight);
            ss += w * delta * (x - mean);
        }

        double centeredScore() {
            return geneScore - mean * score;
        }
    }
}
