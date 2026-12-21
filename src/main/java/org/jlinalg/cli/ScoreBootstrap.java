/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.SplittableRandom;
import org.jlinalg.regression.QuantileRegression;

/** Paired m-of-n sampling of the fixed residual trait and score in R050. */
final class ScoreBootstrap {
    private ScoreBootstrap() {}

    private static final int GRID = 20;

    // Slopes start with OLS, then tau = 1/20,...,19/20. Ratios omit the OLS column.
    record Result(double[] slopes, double[] ratios, double[][] covariance, double[][] ratioCovariance,
                  int signFlips, double[][] ratioDraws) {}

    static Result fit(double[] x, double[] y, int replicates, int m, long seed) throws IOException {
        return fit(x,y,replicates,m,seed,false,null);
    }

    static Result fit(double[] x, double[] y, int replicates, int m, long seed,
                      boolean archive, int[][] draws) throws IOException {
        if (x == null || y == null || x.length != y.length || m < 2 || m > x.length || replicates < 2)
            throw new IOException("Require paired inputs, 2 <= m <= n and at least two bootstrap replicates");
        int n = x.length;
        if (draws != null) {
            if (draws.length != replicates) throw new IOException("Expected one index vector per replicate");
            for (int i = 0; i < replicates; i++) {
                if (draws[i] == null || draws[i].length != m)
                    throw new IOException("Expected m indices in bootstrap replicate " + (i+1));
                for (int index : draws[i]) if (index < 0 || index >= n)
                    throw new IOException("Index out of range in bootstrap replicate " + (i+1));
            }
        }
        double[] point = slopes(x.clone(),y.clone(),new double[n]);
        double[] ratio = ratios(point);
        var rng = new SplittableRandom(seed);
        double[] sx = new double[m], sy = new double[m], scratch = new double[m];
        double[][] samples = new double[replicates][];
        int flips = 0;
        for (int i = 0; i < replicates; i++) {
            for (int j = 0; j < m; j++) {
                int k = draws == null ? rng.nextInt(n) : draws[i][j];
                sx[j] = x[k];
                sy[j] = y[k];
            }
            try {
                samples[i] = slopes(sx,sy,scratch);
            } catch (IOException e) {
                throw new IOException("Bootstrap replicate " + (i+1) + " failed. " + e.getMessage(),e);
            }
            if ((samples[i][0] < 0) != (point[0] < 0)) flips++;
        }

        // The archived qr.boot adjusts only QR slopes, then divides by unscaled OLS.
        // The article scales sampling covariances of both raw slopes and raw ratios.
        double fraction = (double) m/n;
        if (archive) shrink(samples,1,fraction);
        double[][] relative = new double[replicates][];
        for (int i = 0; i < replicates; i++) relative[i] = ratios(samples[i]);
        double factor = archive ? 1 : fraction;
        double[][] joint = covariance(samples,factor);
        double[][] ratioCov = covariance(relative,factor);
        if (!archive) shrink(relative,0,fraction);
        return new Result(point,ratio,joint,ratioCov,flips,relative);
    }

    private static double[] ratios(double[] slopes) throws IOException {
        double[] result = new double[GRID-1];
        for (int i = 0; i < result.length; i++) {
            result[i] = slopes[i+1]/slopes[0];
            if (!Double.isFinite(result[i])) throw new IOException("Nonfinite QR/OLS ratio");
        }
        return result;
    }

    private static double[] means(double[][] rows) {
        double[] avg = new double[rows[0].length];
        for (int i = 0; i < rows.length; i++)
            for (int j = 0; j < avg.length; j++)
                avg[j] += (rows[i][j]-avg[j])/(i+1);
        return avg;
    }

    private static void shrink(double[][] rows, int first, double fraction) throws IOException {
        if (fraction == 1) return;
        double[] avg = means(rows);
        double scale = Math.sqrt(fraction);
        for (double[] row : rows) for (int i = first; i < row.length; i++) {
            row[i] = avg[i] + scale*(row[i]-avg[i]);
            if (!Double.isFinite(row[i])) throw new IOException("Nonfinite m-of-n adjustment");
        }
    }

    private static double[][] covariance(double[][] rows, double factor) throws IOException {
        double[] avg = means(rows);
        double[][] cov = new double[avg.length][avg.length];
        for (double[] row : rows)
            for (int i = 0; i < avg.length; i++)
                for (int j = 0; j <= i; j++) cov[i][j] += (row[i]-avg[i])*(row[j]-avg[j]);
        for (int i = 0; i < avg.length; i++) for (int j = 0; j <= i; j++) {
            double value = cov[i][j]*(factor/(rows.length-1));
            if (!Double.isFinite(value)) throw new IOException("Nonfinite bootstrap covariance");
            cov[i][j] = cov[j][i] = value;
        }
        return cov;
    }

    // Keep centering and cross-products as separate passes. The combined loop in
    // slopes triggered a C2 compiler failure on Temurin 21.0.4 during resampling.
    private static double center(double[] values) throws IOException {
        double mean = 0;
        for (int i = 0; i < values.length; i++) {
            if (!Double.isFinite(values[i]))
                throw new IOException("Expected finite residual scores and phenotypes");
            mean += (values[i]-mean)/(i+1);
        }
        double sum = 0;
        for (int i = 0; i < values.length; i++) {
            values[i] -= mean;
            sum += values[i];
        }
        return sum;
    }

    private static double dot(double[] x, double[] y) {
        double total = 0;
        for (int i = 0; i < x.length; i++) total += x[i]*y[i];
        return total;
    }

    // Center work copies for the intercept. Do not re-standardize on a bootstrap draw.
    private static double[] slopes(double[] x, double[] y, double[] scratch) throws IOException {
        double sumX = center(x), sumY = center(y);
        double xx = dot(x,x), yy = dot(y,y), xy = dot(x,y);
        if (!(xx > 0 && yy > 0) || !Double.isFinite(xx+yy))
            throw new IOException("Check for constant or unrepresentable scores and phenotypes");
        double scale = Math.sqrt(yy)/Math.sqrt(xx);
        double[] result = new double[GRID];
        result[0] = xy/xx;
        if (!Double.isFinite(result[0]) || !(Math.abs(result[0]) > Math.sqrt(Math.ulp(1.0))*Math.max(1,scale)))
            throw new IOException("OLS slope is zero or too close to zero for reliable ratios");
        var profile = new Profile(x,y,scratch,sumX,sumY);
        for (int k = 1; k < GRID; k++) result[k] = profile.solve(k,result[0],scale);
        return result;
    }

    private record Support(double at, double constant, double gradient) {}

    /**
     * Fast two-column specialization of the nonsmoothed quantile LP. For slope b
     * put r=y-b*x. Minimizing over the intercept gives tau*sum(r) minus the
     * smallest n*tau residuals (fractional last weight). Each feasible choice of
     * those weights gives an affine lower bound, tight at its selecting slope.
     * This avoids a general LP factorization at each of 19*B fits.
     */
    private record Profile(double[] x, double[] y, double[] scratch, double sumX, double sumY) {
        double solve(int k, double start, double scale) throws IOException {
            Support left = evaluate(k,start), right = left;
            if (left.gradient == 0) return start;
            double step = scale;
            for (int i = 0; i < 32; i++, step *= 2) {
                if (left.gradient > 0) left = evaluate(k,start-step);
                else if (right.gradient < 0) right = evaluate(k,start+step);
                else break;
            }
            if (left.gradient == 0) return left.at;
            if (right.gradient == 0) return right.at;
            if (left.gradient < 0 && right.gradient > 0) {
                for (int i = 0; i < 100; i++) {
                    double width = right.at-left.at;
                    double mid = left.at + width/2;
                    if (width <= 1e-12*Math.max(scale,Math.abs(mid)) || mid == left.at || mid == right.at)
                        return mid;
                    // Intersect the supporting lines. Bisect if roundoff places
                    // their intersection outside the current open bracket.
                    double b = (left.constant-right.constant)/(right.gradient-left.gradient);
                    boolean interior = b > left.at && b < right.at;
                    if (!interior) b = mid;
                    Support next = evaluate(k,b);
                    if (next.gradient == 0) return b;
                    // The same supporting line is still active at its crossing
                    // with the opposite support, attaining the lower bound.
                    if (interior && ((next.gradient == left.gradient && next.constant == left.constant)
                            || (next.gradient == right.gradient && next.constant == right.constant))) return b;
                    if (next.gradient < 0) left = next;
                    else right = next;
                }
            }
            // Use the general primal-dual certificate if bracketing was inconclusive.
            double[][] design = new double[x.length][2];
            for (int i = 0; i < x.length; i++) {
                design[i][0] = 1;
                design[i][1] = x[i];
            }
            try {
                var fit = QuantileRegression.fitExact(y,design,k/(double) GRID);
                if (fit.converged() && Double.isFinite(fit.beta()[1])) return fit.beta()[1];
            } catch (IllegalArgumentException | ArithmeticException e) {
                throw new IOException("Quantile fit failed at " + k + "/20. " + e.getMessage(),e);
            }
            throw new IOException("Unresolved quantile fit at " + k + "/20");
        }

        private Support evaluate(int k, double b) throws IOException {
            if (!Double.isFinite(b)) throw new IOException("Nonfinite trial slope at " + k + "/20");
            for (int i = 0; i < x.length; i++) scratch[i] = y[i]-b*x[i];
            long units = (long) k*x.length;
            double cut = select(scratch,(int)((units-1)/GRID));
            int below = 0, equal = 0;
            double lowX = 0, lowY = 0, tiedX = 0, tiedY = 0;
            for (int i = 0; i < x.length; i++) {
                double residual = y[i]-b*x[i];
                if (residual < cut) {
                    below++;
                    lowX += x[i];
                    lowY += y[i];
                } else if (residual == cut) {
                    equal++;
                    tiedX += x[i];
                    tiedY += y[i];
                }
            }
            // Distribute the remaining mass evenly among exact ties, including
            // repeated bootstrap observations. Integer units avoid rank rounding.
            double mass = (units - (long) GRID*below)/((double) GRID*equal);
            double tau = k/(double) GRID;
            double gradient = lowX + mass*tiedX - tau*sumX;
            double constant = tau*sumY - (lowY + mass*tiedY);
            if (!(mass > 0 && mass <= 1) || !Double.isFinite(gradient) || !Double.isFinite(constant))
                throw new IOException("Unresolved rank at " + k + "/20");
            return new Support(b,constant,gradient);
        }
    }

    // Three-way selection handles repeated rows. Bound partition work on adversarial inputs.
    private static double select(double[] a, int index) {
        int left = 0, right = a.length-1;
        long budget = 8L*a.length;
        while (left < right) {
            budget -= right-left+1;
            if (budget < 0 || right-left < 12) {
                Arrays.sort(a,left,right+1);
                break;
            }
            double p = a[left], q = a[(left+right)>>>1], r = a[right];
            double pivot = Math.max(Math.min(p,q),Math.min(Math.max(p,q),r));
            int lo = left, hi = right, i = left;
            while (i <= hi) {
                double v = a[i];
                if (v < pivot) {
                    a[i++] = a[lo];
                    a[lo++] = v;
                } else if (v > pivot) {
                    a[i] = a[hi];
                    a[hi--] = v;
                } else i++;
            }
            if (index < lo) right = lo-1;
            else if (index > hi) left = hi+1;
            else return pivot;
        }
        return a[index];
    }
}
