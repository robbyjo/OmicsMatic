/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Normal;

/** Component calculations for the Gaussian observation model in ashr 2.2-63. */
record AshrComponent(String name, boolean normal, double first, double second) {
    private static final double LOG_SQRT_2PI = 0.5 * Math.log(2 * Math.PI);

    AshrComponent {
        if (name.isBlank() || !Double.isFinite(first) || !Double.isFinite(second)
            || (normal ? second < 0 : second < first))
            throw new IllegalArgumentException("Invalid prior component " + name);
    }

    boolean point() { return normal ? second == 0 : first == second; }
    boolean zero() { return point() && first == 0; }
    double priorMean() { return normal ? first : first / 2 + second / 2; }
    double priorSd() { return normal ? second : (second-first) / Math.sqrt(12); }

    double priorCdf(double value) {
        if (point()) return value >= first ? 1 : 0;
        if (normal) return cdf((value-first)/second);
        return Math.max(0, Math.min(1, (value-first)/(second-first)));
    }

    double logLikelihood(double x, double se) {
        if (normal || point()) {
            double sd = normal ? Math.hypot(se,second) : se;
            return logPhiDensity((x-first)/sd) - Math.log(sd);
        }
        // The original uses the lower-tail log CDF on the reflected endpoints.
        // Its subtraction can set a negligible tail component's density to zero.
        double a = logCdf((x-first)/se), b = logCdf((x-second)/se);
        return a + Math.log(1-Math.exp(b-a)) - Math.log(second-first);
    }

    record Moments(double mean, double secondMoment) { }

    Moments moments(double x, double se) {
        if (point()) return new Moments(first,first*first);
        if (normal) {
            double scale = Math.hypot(se,second);
            double w = second / scale, u = se / scale;
            double mean = u*u*first + w*w*x;
            double sd = se*w;
            return new Moments(mean,sd*sd + mean*mean);
        }
        double a = (first-x)/se, b = (second-x)/se;
        double e = truncMean(a,b);
        return new Moments(x + se*e, x*x + 2*x*se*e + se*se*truncSecond(a,b));
    }

    double posteriorCdf(double x, double se, double value) {
        if (point()) return first <= value ? 1 : 0;
        if (normal) {
            double scale = Math.hypot(se,second), w = second/scale, u = se/scale;
            return cdf((value-(w*w*x+u*u*first))/(se*w));
        }
        if (value < first) return 0;
        if (value >= second) return 1;
        double a = logCdf((x-first)/se);
        double numerator = Math.exp(logCdf((x-value)/se)-a)-1;
        double denominator = Math.exp(logCdf((x-second)/se)-a)-1;
        double prob = numerator/denominator;
        return Double.isNaN(prob) ? (value-first)/(second-first) : prob;
    }

    // The reflection and tail bounds follow R/truncnorm.R. They govern the
    // posterior mean and second moment when the observation lies outside a component.
    private static double truncMean(double a, double b) {
        boolean flip = (a>0 && b>0) || b>Math.abs(a);
        if (flip) { double old=a; a=-b; b=-old; }
        double denom=logSubtract(logCdf(b),logCdf(a));
        double mean=Double.isInfinite(denom) ? (a+b)/2
                : -Math.exp(logSubtract(logPhiDensity(b),logPhiDensity(a))-denom);
        if (b<0) {
            double lower=Math.max(b+1/b,(a+b)/2);
            if (mean<lower || mean>b) mean=lower;
        }
        return flip ? -mean : mean;
    }

    private static double truncSecond(double a, double b) {
        if (a>0 && b>0) { double old=a; a=-b; b=-old; }
        double denom=logSubtract(logCdf(b),logCdf(a));
        if (Double.isInfinite(denom)) return Math.pow((a+b)/2,2);
        double moment=1;
        if (Double.isFinite(a)) moment+=a*Math.exp(logPhiDensity(a)-denom);
        if (Double.isFinite(b)) moment-=b*Math.exp(logPhiDensity(b)-denom);
        if (b<0) {
            double upper=Math.min(b*b+2*(1+1/(b*b)),(a*a+a*b+b*b)/3);
            if (moment < b*b || moment > upper) moment=upper;
        }
        return moment;
    }

    private static double logSubtract(double larger,double smaller) {
        if (larger==smaller) return Double.NEGATIVE_INFINITY;
        return larger + Math.log(-Math.expm1(smaller-larger));
    }
    private static double logPhiDensity(double z) { return -0.5*z*z-LOG_SQRT_2PI; }
    private static double cdf(double z) { return Normal.cumulative(z,0,1,true,false); }
    private static double logCdf(double z) { return Normal.cumulative(z,0,1,true,true); }
}
