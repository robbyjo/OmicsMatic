/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Normal;
import static org.jlinalg.cli.MetalPooling.*;

/** Sequential sample-overlap estimation on independent summary tables, in caller-specified order. */
final class MetalOverlap {
    private final SortedMap<Integer,Bin> bins = new TreeMap<>();
    private final double cutoff;
    private boolean estimated;

    MetalOverlap(double cutoff) { this.cutoff = cutoff; }

    private static int interval(Marker prior, Row row) throws IOException {
        double n = prior.adjustedN() + row.n();
        if (n > Integer.MAX_VALUE) throw new IOException("Overlap sample size exceeds the reference bin range");
        return (int)n / 1000;
    }

    boolean estimated() { return estimated; }

    void observe(Marker prior, Row row) throws IOException {
        if (prior == null) return;
        Bin bin = bins.computeIfAbsent(interval(prior,row),i -> new Bin());
        bin.shared++;
        double a = prior.pooledZ(), b = row.z();
        if (Math.abs(a) < cutoff && Math.abs(b) < cutoff) bin.add(a,b);
    }

    double correlation(Marker prior, Row row) throws IOException {
        if (prior == null) return 0;
        Bin bin = bins.get(interval(prior,row));
        if (bin == null) throw new IOException("Unexpected marker or weight change for " + row.id());
        return bin.rho;
    }

    int estimate(int study, VariantScoreAnalysis.TableWriter results, List<String> warnings) throws IOException {
        int empty = 0, singular = 0, sparse = 0;
        for (var e : bins.entrySet()) {
            Bin bin = e.getValue();
            bin.rho = bin.fit(cutoff);
            if (bin.fitted==0) empty++;
            else if (bin.zeroPair || bin.rho>=0.999999) singular++;
            else if (bin.fitted<2) sparse++;
            long lower = e.getKey()*1000L;
            results.printRecord(study,lower,lower+1000,bin.shared,bin.fitted,bin.rho);
        }
        if (empty>0) warnings.add("Study " + study + " has " + empty + " shared overlap bins with no pairs below the cutoff. "
                + "The historical correction uses zero here. Check the marker population before interpretation.");
        if (singular>0) warnings.add("Study " + study + " has " + singular + " boundary overlap fits. Check zero scores and duplicated cohorts before interpreting N.");
        if (sparse>0) warnings.add("Study " + study + " has " + sparse + " overlap bins with only one retained pair. Inspect overlap.tsv before interpreting the estimate.");
        estimated = true;
        return bins.size();
    }

    /** Sufficient statistics for the bivariate normal conditional on both absolute Z values being below c. */
    static final class Bin {
        int shared, fitted;
        double rho;
        boolean zeroPair;
        private double squares, products;
        private double squareAtZero, cutoffSquared;

        void add(double x, double y) {
            fitted++;
            zeroPair |= x==0 && y==0;
            squares += x*x+y*y;
            products += x*y;
        }

        double fit(double cutoff) throws IOException {
            if (fitted==0) return 0;
            // A joint zero has infinite density at the historical starting point rho=1.
            if (zeroPair) return 1;
            double central = 2*Normal.cumulative(cutoff,0,1,true,false)-1;
            squareAtZero = positive(central*central,"central normal probability");
            cutoffSquared = positive(cutoff*cutoff,"squared Z cutoff");
            return Math.max(0,minimize());
        }

        // Integrate the derivative of the probability of the central square with respect
        // to asin(rho). The change of variable cancels the endpoint singularity.
        private double density(double angle) {
            double s = Math.sin(angle);
            return Math.exp(-cutoffSquared/(1+s)) - Math.exp(-cutoffSquared/(1-s));
        }
        private double integral(double a, double b, double left, double center, double right,
                                double coarse, double epsilon, int depth) throws IOException {
            double m = (a+b)*.5;
            double q1 = density((a+m)*.5), q3 = density((m+b)*.5);
            double lo = (m-a)*(left+4*q1+center)/6;
            double hi = (b-m)*(center+4*q3+right)/6;
            double difference = lo+hi-coarse;
            if (Math.abs(difference)<=15*epsilon) return lo+hi+difference/15;
            if (depth==0) throw new IOException("Overlap normal integral did not converge. Check the Z cutoff");
            return integral(a,m,left,q1,center,lo,epsilon*.5,depth-1)
                    + integral(m,b,center,q3,right,hi,epsilon*.5,depth-1);
        }

        private double loss(double r) throws IOException {
            double variance = (1-r)*(1+r);
            if (variance<=0) return Double.POSITIVE_INFINITY;
            double end = Math.asin(Math.abs(r)), mid = density(end*.5), last = density(end);
            double area = squareAtZero+integral(0,end,0,mid,last,end*(4*mid+last)/6,2e-14,22)/Math.PI;
            double quadratic = (squares-2*r*products)/(2*variance);
            return finite(quadratic+fitted*(Math.log(area)+.5*Math.log(variance)),"overlap likelihood");
        }

        /** Brent minimization with the initial points and convergence rule of the source profile. */
        private double minimize() throws IOException {
            double low = -1, high = 1-2/(1+.61803399);
            double x = 1, second = x, third = x, fx = Double.POSITIVE_INFINITY, fs = fx, ft = fx;
            double step = 0, span = 0;
            for (int it=0; it<200; it++) {
                double middle = (high+low)*.5;
                double tolerance = 3e-10 + 1e-6*Math.abs(x);
                if (Math.abs(x-middle)+(high-low)*.5<=2*tolerance) return x;
                double limit = span;
                span = step;
                boolean interpolate = Math.abs(limit)>tolerance;
                if (interpolate) {
                    double ds = x-second, dt = x-third;
                    double ls = ds*(fx-ft), lt = dt*(fx-fs);
                    double divisor = 2*(lt-ls);
                    double offset = (ds*ls-dt*lt)/divisor;
                    // At the initial infinite endpoint the reference takes one minimum step.
                    if (!Double.isFinite(fs)) step = -tolerance;
                    else if (!Double.isFinite(offset) || Math.abs(offset)>=Math.abs(limit)*.5
                            || x+offset<=low || x+offset>=high) interpolate = false;
                    else step = Math.min(x+offset-low,high-x-offset)<2*tolerance
                            ? Math.copySign(tolerance,middle-x) : offset;
                }
                if (!interpolate) {
                    span = (x>=middle ? low : high)-x;
                    step = .38196601*span;
                }
                double trial = x + (Math.abs(step)>=tolerance ? step : Math.copySign(tolerance,step));
                double value = loss(trial);
                boolean better = value<=fx;
                if (trial<x) {
                    if (better) high = x; else low = trial;
                } else {
                    if (better) low = x; else high = trial;
                }
                if (better || value<=fs || second==x) {
                    third = second; ft = fs;
                    second = better ? x : trial; fs = better ? fx : value;
                    if (better) { x = trial; fx = value; }
                } else if (value<=ft || third==second || third==x) {
                    third = trial; ft = value;
                }
            }
            throw new IOException("Overlap optimizer exhausted 200 iterations. Check contributing markers and Z scores");
        }
    }
}
