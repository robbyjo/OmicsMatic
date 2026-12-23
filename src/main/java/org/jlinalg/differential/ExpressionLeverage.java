/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

/** Diagonal of the projection used by edgeR filterByExpr for a supplied design. */
public final class ExpressionLeverage {
    private ExpressionLeverage() { }

    /**
     * Compute stats::hat(design) with observations in rows. R prepends an intercept
     * even when the supplied columns already span it. Columns with negligible
     * residual norm relative to their original norm are deferred in input order.
     * The caller's design is unchanged.
     *
     * @param design finite, rectangular design with at least one sample
     * @return one leverage per sample
     * @throws IllegalArgumentException if the matrix or numerical result is invalid
     */
    public static double[] hat(double[][] design) {
        return new ExpressionQr(design, true).leverage();
    }
}
