/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.EnumSet;
import org.jlinalg.regression.RBinomialLine;

/** Unpenalized binomial/logit working fits with stats::glm's default convergence criterion. */
final class SnapAtacBinomial {
    private SnapAtacBinomial() { }

    enum Warning {
        FRACTIONAL("non-integer successes in a binomial glm"),
        CONVERGENCE("glm.fit: algorithm did not converge"),
        BOUNDARY("glm.fit: fitted probabilities numerically 0 or 1 occurred");
        final String message;
        Warning(String message) { this.message = message; }
    }

    record Fit(double beta, double se, double z, double p, double logP, EnumSet<Warning> warnings) {}

    static Fit fit(double[] x, double[] y) throws IOException {
        return fit(x, y, true);
    }

    static Fit fit(double[] x, double[] y, boolean positiveOnly) throws IOException {
        if (x.length != y.length || y.length < 2)
            throw new IOException("The slope is not estimable after omitting missing expression values.");
        var line = RBinomialLine.fit(x, y, false);
        EnumSet<Warning> warnings = EnumSet.noneOf(Warning.class);
        if (line.fractionalResponse()) warnings.add(Warning.FRACTIONAL);
        if (!line.converged()) warnings.add(Warning.CONVERGENCE);
        if (line.probabilityBoundary()) warnings.add(Warning.BOUNDARY);
        double beta = line.slope(), se = line.slopeSE(), statistic = beta / se;
        double p = positiveOnly && statistic < 0 ? 1 : 2 * jdistlib.Normal.cumulative(Math.abs(statistic), 0, 1, false, false);
        return new Fit(beta, se, statistic, p, p == 1 ? 0 : -Math.log10(p), warnings);
    }
}
