/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Two one-dimensional normal components. Compare E and V as in mclust 6.1.4. */
final class UnivariateMixture {
    static final int SUBSET = 2000;
    private static final double EPS = Math.ulp(1.0);
    private static final double LOG_2_PI = 1.837877066409345;
    private static final double TOLERANCE = 1e-5;

    private UnivariateMixture() {}

    record Fit(String model, double logLikelihood, double bic, int iterations, double[][] posterior) {}
    record Selection(Fit best, Fit equal, Fit variable) {}
    private record Component(double weight, double mean, double variance) {}

    static Selection fit(double[] x, MrPressoRandom random) {
        if (x.length < 3) throw new IllegalArgumentException("Supply at least three cells");
        double[] initial = x;
        if (x.length > SUBSET) {
            int[] ids = subset(x.length, random);
            initial = new double[SUBSET];
            for (int i = 0; i < ids.length; i++) initial[i] = x[ids[i]];
        }
        double boundary = split(initial);
        Fit e = fit(x, initial, boundary, true);
        Fit v = fit(x, initial, boundary, false);
        if (e == null && v == null) throw new IllegalArgumentException("Both variance models are singular");
        return new Selection(e == null || v != null && v.bic > e.bic ? v : e, e, v);
    }

    // R sample.int switches to duplicate rejection when n > 1e7 and size <= n/2.
    // Otherwise a sparse Fisher-Yates permutation preserves R's draws without
    // allocating an index array the size of the cell population.
    static int[] subset(int n, MrPressoRandom random) {
        if (n <= SUBSET) throw new IllegalArgumentException("Use all rows for small samples");
        int[] result = new int[SUBSET];
        if (n > 10_000_000) {
            var used = new java.util.HashSet<Integer>();
            for (int i = 0; i < SUBSET; i++) {
                int pick;
                do pick = random.sampleIndex(n); while (!used.add(pick));
                result[i] = pick;
            }
        } else {
            var swaps = new java.util.HashMap<Integer,Integer>();
            for (int i = 0; i < SUBSET; i++) {
                int last = n-1-i;
                int pick = random.sampleIndex(last+1);
                result[i] = swaps.getOrDefault(pick, pick);
                swaps.put(pick, swaps.getOrDefault(last, last));
            }
        }
        return result;
    }

    // qclass(k = 2) increases the number of equally spaced type-7 quantiles
    // until there are at least three distinct breaks. Ties go to the upper class.
    private static double split(double[] x) {
        double[] sorted = x.clone();
        Arrays.sort(sorted);
        int last = sorted.length-1;
        if (sorted[0] == sorted[last]) throw new IllegalArgumentException("Constant initialization values");
        double[] cuts = new double[sorted.length+2];
        for (int intervals = 2; intervals < cuts.length; intervals++) {
            cuts[0] = sorted[0];
            int size = 1;
            for (int j = 1; j < intervals; j++) {
                double index = 1.0 + last * (j * (1.0 / intervals));
                int low = (int) index - 1;
                double f = index - (low + 1);
                double value = sorted[low];
                if (f > 0 && value != sorted[low+1]) value = (1-f)*value + f*sorted[low+1];
                if (value > cuts[size-1]) cuts[size++] = value;
            }
            if (sorted[last] > cuts[size-1]) cuts[size++] = sorted[last];
            if (size < 3) continue;
            if (size == 3) return cuts[1];
            // Remove left endpoints of the narrowest intervals, in stable order.
            int[] keep = {-1,-1};
            for (int i = 0; i < size-1; i++) {
                double width = cuts[i+1]-cuts[i];
                if (keep[0] < 0 || width >= cuts[keep[0]+1]-cuts[keep[0]]) {
                    keep[1] = keep[0];
                    keep[0] = i;
                } else if (keep[1] < 0 || width >= cuts[keep[1]+1]-cuts[keep[1]]) {
                    keep[1] = i;
                }
            }
            return cuts[Math.max(keep[0],keep[1])];
        }
        throw new IllegalArgumentException("Cannot separate initialization quantiles");
    }

    private static Fit fit(double[] x, double[] initial, double boundary, boolean equal) {
        double[][] z = new double[2][x.length];
        for (int i = 0; i < initial.length; i++) z[initial[i] < boundary ? 0 : 1][i] = 1;
        if (initial != x) {
            Component[] start = maximize(initial, z, equal, 0);
            if (start == null || !Double.isFinite(expect(x, z, start))) return null;
        }
        double previous = Double.NEGATIVE_INFINITY;
        for (int iteration = 1; iteration <= 10000; iteration++) {
            Component[] params = maximize(x, z, equal, EPS);
            if (params == null) return null;
            double ll = expect(x, z, params);
            if (!Double.isFinite(ll)) return null;
            if (Math.abs(previous-ll) / (1 + Math.abs(ll)) <= TOLERANCE) {
                double bic = 2*ll - (equal ? 4 : 5)*Math.log(x.length);
                return new Fit(equal ? "E" : "V", ll, bic, iteration, z);
            }
            previous = ll;
        }
        throw new IllegalArgumentException("Mixture did not converge in 10000 iterations");
    }

    private static Component[] maximize(double[] x, double[][] z, boolean equal, double varianceFloor) {
        Component[] result = new Component[2];
        double squares = 0;
        for (int j = 0; j < 2; j++) {
            double[] w = z[j];
            double count = 0, total = 0;
            for (int i = 0; i < x.length; i++) {
                count += w[i];
                total += w[i]*x[i];
            }
            if (count <= Math.sqrt(EPS)) return null;
            double mean = total/count;
            if (!equal) squares = 0;
            for (int i = 0; i < x.length; i++) {
                double d = x[i]-mean;
                squares += w[i]*(d*d);
            }
            result[j] = new Component(count/x.length, mean, squares/count);
        }
        if (equal) {
            for (int j = 0; j < 2; j++)
                result[j] = new Component(result[j].weight, result[j].mean, squares/x.length);
        }
        for (Component c : result)
            if (!Double.isFinite(c.variance) || c.variance <= varianceFloor) return null;
        return result;
    }

    private static double expect(double[] x, double[][] z, Component[] params) {
        Component a = params[0], b = params[1];
        double logA = Math.log(a.weight), logB = Math.log(b.weight);
        double scaleA = LOG_2_PI + Math.log(a.variance), scaleB = LOG_2_PI + Math.log(b.variance);
        double ll = 0;
        for (int i = 0; i < x.length; i++) {
            double da = x[i]-a.mean, db = x[i]-b.mean;
            double u = logA - (scaleA + da*da/a.variance)/2;
            double v = logB - (scaleB + db*db/b.variance)/2;
            double delta = Math.abs(u-v);
            double smaller = delta > 708 ? 0 : Math.exp(-delta);
            double inverse = 1/(1+smaller);
            z[0][i] = u >= v ? inverse : smaller*inverse;
            z[1][i] = u >= v ? smaller*inverse : inverse;
            ll += Math.log(1+smaller) + Math.max(u,v);
        }
        return ll;
    }
}
