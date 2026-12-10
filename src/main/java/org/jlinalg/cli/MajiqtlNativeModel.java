/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** Independent implementation of the P190 weighted max-T calibration conditional on its null draws. */
final class MajiqtlNativeModel {
    static final double[] DEFAULT_GRID = {0,.25,.5,.75,1,1.5,2,2.5,3,3.5,4,4.5,5,7.5,10};
    private static final int MAX_ITERATIONS = 1000;
    private static final double VOLUME_TOLERANCE = 1e-5;

    record Result(double[] bounds, double scale, double volume, double statistic,
                  double p, int exceedances, boolean volumeMatched) {}

    private MajiqtlNativeModel() {}

    /** NumPy linear sample quantile, including its upper-end interpolation arithmetic. */
    static double maxTQuantile(double[][] draws, double fwer) {
        double[] maxima = new double[draws[0].length];
        for (double[] pair : draws) {
            for (int i=0; i<maxima.length; i++) maxima[i] = Math.max(maxima[i], Math.abs(pair[i]));
        }
        Arrays.sort(maxima);
        double position = (maxima.length-1) * (1.0-fwer);
        int lower = (int) Math.floor(position);
        int upper = (int) Math.ceil(position);
        double fraction = position-lower;
        double span = maxima[upper]-maxima[lower];
        return fraction < .5 ? maxima[lower]+span*fraction : maxima[upper]-span*(1-fraction);
    }

    /** Least nonnegative binary64 scale for which abs <= weight*scale, including rounding at a tie. */
    private static double inclusionScale(double abs, double weight) {
        if (abs == 0) return 0;
        double estimate = abs/weight;
        long low;
        long high;
        if (estimate*weight < abs) {
            double next = Math.nextUp(estimate);
            if (next*weight >= abs) return next;
            low = Double.doubleToRawLongBits(next);
            high = Double.doubleToRawLongBits(Double.POSITIVE_INFINITY);
        } else {
            double previous = Math.nextDown(estimate);
            if (previous*weight < abs) return estimate;
            if (Math.nextDown(previous)*weight < abs) return previous;
            low = 0;
            high = Double.doubleToRawLongBits(previous);
        }
        // Products that round to a subnormal can have a longer plateau.
        while (high-low > 1) {
            long mid = low + (high-low)/2;
            if (Double.longBitsToDouble(mid)*weight < abs) low = mid;
            else high = mid;
        }
        return Double.longBitsToDouble(high);
    }

    static Result calibrate(double[][] draws, double[] statistics, double[] predictions,
                            double lambda, double fwer, double quantile) {
        int replicates = draws[0].length;
        double[] inclusion = new double[replicates];
        double[] weights = new double[statistics.length];
        double minimumWeight = Double.POSITIVE_INFINITY;
        double maximumWeight = 0;
        for (int i=0; i<weights.length; i++) {
            double weight = Math.exp(lambda*(1-predictions[i]));
            if (!(weight > 0) || !Double.isFinite(weight)) {
                throw new IllegalArgumentException("The supplied GP prediction and lambda produce a zero or nonfinite weight");
            }
            weights[i] = weight;
            minimumWeight = Math.min(minimumWeight,weight);
            maximumWeight = Math.max(maximumWeight,weight);
            for (int r=0; r<replicates; r++) {
                double abs = Math.abs(draws[i][r]);
                if (abs > inclusion[r]*weight) inclusion[r] = inclusionScale(abs,weight);
            }
        }
        Arrays.sort(inclusion);
        double lower = quantile/maximumWeight;
        double upper = quantile/minimumWeight;
        if (!Double.isFinite(upper) || !Double.isFinite(lower+upper)) {
            throw new IllegalArgumentException("The weighted critical scale exceeds the finite numerical range");
        }
        double scale = 0;
        double volume = 0;
        double target = 1.0-fwer;
        for (int i=0; i<MAX_ITERATIONS; i++) {
            scale = (lower+upper)/2;
            int left = 0;
            int right = replicates;
            while (left < right) {
                int mid = left+(right-left)/2;
                if (inclusion[mid] <= scale) left = mid+1;
                else right = mid;
            }
            volume = (double) left/replicates;
            if (Math.abs(volume-target) <= VOLUME_TOLERANCE || lower == upper) break;
            if (volume < target) {
                if (lower == scale) break;
                lower = scale;
            } else {
                if (upper == scale) break;
                upper = scale;
            }
        }
        double[] bounds = new double[weights.length];
        double[] maxima = new double[replicates];
        Arrays.fill(maxima,Double.NEGATIVE_INFINITY);
        double observed = Double.NEGATIVE_INFINITY;
        for (int i=0; i<weights.length; i++) {
            double bound = weights[i]*scale;
            if (!Double.isFinite(bound)) throw new IllegalArgumentException("The weighted boundary is nonfinite");
            bounds[i] = bound;
            observed = Math.max(observed,Math.abs(statistics[i])-bound);
            for (int r=0; r<replicates; r++) {
                maxima[r] = Math.max(maxima[r],Math.abs(draws[i][r])-bound);
            }
        }
        int exceedances = 0;
        for (double simulated : maxima) if (observed < simulated) exceedances++;
        return new Result(bounds,scale,volume,observed,(double)exceedances/replicates,exceedances,
                          Math.abs(volume-target) <= VOLUME_TOLERANCE);
    }
}
