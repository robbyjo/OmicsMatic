/* SPDX-License-Identifier: GPL-3.0-or-later
 * Wald alternatives from Love, Huber and Anders, DESeq2 1.52.0 R/results.R
 * and R/core.R (LGPL >= 3). Java implementation for unshrunken fits. */
package org.jlinalg.sequence;

import jdistlib.Normal;
import jdistlib.T;

/** Test an already estimated log2 fold change. No count or dispersion fitting. */
public final class Deseq2Wald {
    private Deseq2Wald() {}

    /** The names correspond exactly to DESeq2 altHypothesis choices. */
    public enum Alternative { greaterAbs, greaterAbs2014, greaterAbsUPSHOT, lessAbs, greater, less }

    public record Result(double statistic, double pvalue) {}

    public record Test(Alternative alternative, double threshold, boolean useT) {
        public Test {
            if (alternative == null || !Double.isFinite(threshold) || threshold < 0)
                throw new IllegalArgumentException("Specify an alternative and a finite nonnegative log2 threshold");
            if (alternative == Alternative.lessAbs && threshold == 0)
                throw new IllegalArgumentException("lessAbs needs a positive --lfc-threshold");
            if (useT && alternative == Alternative.greaterAbsUPSHOT)
                throw new IllegalArgumentException("DESeq2 does not support greaterAbsUPSHOT with t degrees of freedom");
        }

        private double upper(double q, double df) {
            return useT ? T.cumulative(q,df,false,false) : Normal.cumulative(q,0,1,false,false);
        }

        /** Supply positive finite degrees of freedom for a t test. Normal tests ignore df. */
        public Result evaluate(double lfc, double se, double df) {
            if (!Double.isFinite(lfc) || !(se > 0 && Double.isFinite(se)))
                throw new IllegalArgumentException("Use a finite unshrunken coefficient and a positive finite lfcSE");
            if (useT && !(df > 0 && Double.isFinite(df)))
                throw new IllegalArgumentException("Use positive finite tDegreesFreedom");
            double z = lfc/se;
            double outside = (Math.abs(lfc)-threshold)/se;
            double opposite = (Math.abs(lfc)+threshold)/se;
            // For directional tests DESeq2 truncates the *statistic* but
            // computes the probability from the untruncated score.
            Result result = switch (alternative) {
                case greaterAbs -> new Result(z,upper(outside,df)+upper(opposite,df));
                case greaterAbs2014 -> new Result(Math.signum(lfc)*Math.max(0,outside),
                        Math.min(1,2*upper(outside,df)));
                case lessAbs -> new Result(Math.max(0,-outside),upper(-outside,df));
                case greater -> {
                    double q = (lfc-threshold)/se;
                    yield new Result(Math.max(0,q),upper(q,df));
                }
                case less -> {
                    double q = (lfc+threshold)/se;
                    yield new Result(Math.min(0,q),upper(-q,df));
                }
                case greaterAbsUPSHOT -> {
                    if (threshold == 0) yield new Result(z,2*upper(Math.abs(z),df));
                    double a = opposite, b = outside;
                    double p = 2/(b-a)*(-a*upper(a,df) + Normal.density(a,0,1,false)
                            + b*upper(b,df) - Normal.density(b,0,1,false));
                    yield new Result(z,p);
                }
            };
            if (!Double.isFinite(result.statistic) || !(result.pvalue >= 0 && result.pvalue <= 1))
                throw new ArithmeticException("Nonfinite Wald statistic or invalid probability. Check the coefficient, SE and threshold scale");
            return result;
        }
    }
}
