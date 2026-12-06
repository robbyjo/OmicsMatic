/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.mr;

import org.jlinalg.regression.RSmallWeightedQr;

/** The R lm working fit used by TwoSampleMR's IVW and Egger regressions. */
final class TwoSampleMrSmallQr {
    private TwoSampleMrSmallQr() { }

    record Fit(int rank, double[] coefficients, double[] covarianceDiagonal,
               double residualVariance, double sigma, boolean essentiallyPerfect) { }

    static Fit fit(double[] x, double[] y, double[] weights, boolean intercept) {
        var result = RSmallWeightedQr.fit(x, y, weights, intercept);
        return new Fit(result.rank(), result.coefficients(), result.covarianceDiagonal(),
                result.residualVariance(), result.sigma(), result.essentiallyPerfect());
    }
}
