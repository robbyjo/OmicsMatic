/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import jdistlib.Normal;
import jdistlib.T;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegrator;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegratorFactory;
import org.jlinalg.stats.MixedComparisons.Difference;
import org.jlinalg.stats.MixedComparisons.Result;

/** Two-sided Dunnett reference for equally replicated visits versus a shared control.
 * The reference has common df and correlation 1/2. With contrast-specific paired
 * standard errors this is a reference approximation, not a fitted covariance. */
final class RepeatedDunnett {
    private RepeatedDunnett() {}
    private static final GaussIntegrator COARSE = new GaussIntegratorFactory().legendre(12);
    private static final GaussIntegrator FINE = new GaussIntegratorFactory().legendre(20);
    private static final GaussIntegrator EXTRA = new GaussIntegratorFactory().legendre(32);

    static List<Result> adjust(List<Difference> tests, double alpha) {
        int m = tests.size();
        double df = tests.get(0).df();
        if (m > 128 || !(alpha > 0 && alpha < 1))
            throw new IllegalArgumentException("Check alpha and supply at most 128 comparisons per Dunnett family");
        double critical = critical(m,df,alpha);
        List<Result> values = new ArrayList<>();
        for (Difference d : tests) {
            if (d.df() != df) throw new IllegalArgumentException("Dunnett requires common denominator df");
            double width = critical * d.se();
            if (!(width > 0 && Double.isFinite(width + Math.abs(d.estimate()))))
                throw new IllegalArgumentException("Rescale input or check alpha for Dunnett intervals");
            values.add(new Result(tail(m,df,Math.abs(d.t())),d.estimate()-width,d.estimate()+width));
        }
        return values;
    }

    static double critical(int m, double df, double alpha) {
        // Unadjusted and Bonferroni quantiles bound the simultaneous critical value.
        double lo = T.quantile(alpha/2,df,false,false);
        double hi = T.quantile(alpha/(2*m),df,false,false);
        if (!(lo > 0 && lo <= hi && Double.isFinite(hi)))
            throw new IllegalArgumentException("Dunnett quantile bounds unavailable. Check alpha and residual df");
        for (int i=0; i<60 && hi-lo>2e-12*lo; i++) {
            double x = lo+(hi-lo)/2;
            if (tail(m,df,x)>alpha) lo=x;
            else hi=x;
        }
        return lo+(hi-lo)/2;
    }

    static double tail(int m, double df, double t) {
        if (!(m >= 1 && df >= 1 && Double.isFinite(df) && t >= 0 && Double.isFinite(t)))
            throw new IllegalArgumentException("Invalid Dunnett family, degrees of freedom or test statistic");
        double single = 2*T.cumulative(t,df,false,false);
        if (!(single > 0 && single <= 1))
            throw new IllegalArgumentException("Dunnett marginal tail outside floating-point range");
        if (m == 1 || t == 0) return single;
        double a = ratio(m,df,t,COARSE);
        double b = ratio(m,df,t,FINE);
        if (!(Math.abs(a-b) <= 1e-9*b)) {
            double c = ratio(m,df,t,EXTRA);
            if (!(Math.abs(b-c) <= 1e-9*c))
                throw new IllegalArgumentException("Dunnett quadrature failed to converge. Check scale and family size");
            b = c;
        }
        return Math.min(1.0, single * Math.min(m,Math.max(1,b)));
    }

    // Conditional on common normal Z and chi scale S, the m comparisons are
    // independent. Integrate their union tail divided by the single tail, then
    // use the exact univariate t probability for scale. This avoids 1-CDF loss.
    private static double ratio(int m, double df, double t, GaussIntegrator rule) {
        // Write S = u * sqrt(df/(df+t^2)). Under this substitution the integrand
        // for a single exceedance is concentrated near u=sqrt(df), even in far tails.
        double root = Math.sqrt(df), scale = t/Math.hypot(root,t);
        double lower = Math.max(0,root-11), upper = root+11;
        double numerator = 0, denominator = 0;
        for (double start=lower; start<upper; start+=3) {
            double half = Math.min(3,upper-start)/2;
            for (int i=0; i<rule.getNumberOfPoints(); i++) {
                double u = start+half*(1+rule.getPoint(i));
                double q = scale*u;
                double base = (df-1)*Math.log1p((u-root)/root) - (u-root)*(u+root)/2;
                // The half-normal integral is concentrated around q/sqrt(2).
                double centre = q/Math.sqrt(2);
                double weight = half*rule.getWeight(i);
                for (double left=Math.max(0,centre-11); left<centre+11; left+=3) {
                    double h = Math.min(3,centre+11-left)/2;
                    for (int j=0; j<rule.getNumberOfPoints(); j++) {
                        double z = left+h*(1+rule.getPoint(j));
                        double p = Normal.cumulative(2*centre-z,0,1,false,false)
                                + Normal.cumulative(2*centre+z,0,1,false,false);
                        if (p == 0) continue;
                        p = Math.min(1,p);
                        double w = weight*h*rule.getWeight(j)
                                * Math.exp(base + (q*q-z*z)/2 + Math.log(p));
                        denominator += w;
                        numerator += w * (-Math.expm1(m*Math.log1p(-p))/p);
                    }
                }
            }
        }
        return numerator/denominator;
    }
}
