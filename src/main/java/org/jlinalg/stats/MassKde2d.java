/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;

/** Axis-aligned bivariate Gaussian density using the bandwidth convention of MASS::kde2d. */
public final class MassKde2d {
    private static final double PHI = 1 / Math.sqrt(2 * Math.PI);
    private MassKde2d() {}

    public enum Assignment { NEAREST, BILINEAR }

    /** Newly allocated axes and densities. The first index of z corresponds to x. */
    public record Grid(double[] x, double[] y, double[][] z, double hx, double hy) {
        /** Sample within the grid. Nearest-neighbor ties go to the smaller coordinate. */
        public double sample(double px, double py, Assignment assignment) {
            int i = lower(x, px), j = lower(y, py);
            if (assignment == Assignment.NEAREST) {
                if (i+1 < x.length && x[i+1]-px < px-x[i]) i++;
                if (j+1 < y.length && y[j+1]-py < py-y[j]) j++;
                return z[i][j];
            }
            if (assignment != Assignment.BILINEAR) throw new IllegalArgumentException("Specify an assignment");
            double a = alongX(i, j, px);
            if (py == y[j]) return a;
            return a + (alongX(i, j+1, px)-a) * ((py-y[j])/(y[j+1]-y[j]));
        }

        private double alongX(int i, int j, double px) {
            if (px == x[i]) return z[i][j];
            return z[i][j] + (z[i+1][j]-z[i][j]) * ((px-x[i])/(x[i+1]-x[i]));
        }

        private static int lower(double[] axis, double value) {
            if (!(axis[0] <= value && value <= axis[axis.length-1]))
                throw new IllegalArgumentException("Sample outside the density grid");
            int low = 0, high = axis.length;
            while (low+1 < high) {
                int mid = (low+high) >>> 1;
                if (axis[mid] <= value) low = mid;
                else high = mid;
            }
            return low;
        }
    }

    /** Linear interpolation between order statistics using R's default type 7. */
    public static double quantile(double[] values, double probability) {
        if (!(probability >= 0 && probability <= 1))
            throw new IllegalArgumentException("Probability must be in [0,1]");
        return at(sorted(values), probability);
    }

    private static double[] sorted(double[] values) {
        if (values == null || values.length == 0) throw new IllegalArgumentException("Expected observations");
        double[] copy = values.clone();
        Arrays.sort(copy);
        if (!Double.isFinite(copy[0]) || !Double.isFinite(copy[copy.length-1]))
            throw new IllegalArgumentException("Coordinates and densities must be finite");
        return copy;
    }

    private static double at(double[] sorted, double p) {
        double index = 1 + (sorted.length-1)*p;
        int low = (int)index-1;
        double fraction = index - (low+1);
        if (fraction == 0 || sorted[low] == sorted[low+1]) return sorted[low];
        return (1-fraction)*sorted[low] + fraction*sorted[low+1];
    }

    private static double automatic(double[] sorted) {
        int n = sorted.length;
        if (n < 2) throw new IllegalArgumentException("Automatic bandwidth needs at least two observations");
        double iqr = at(sorted, .75) - at(sorted, .25);
        double center = sorted[n/2], sum = 0;
        for (double v : sorted) sum += v-center;
        double mean = sum/n, squares = 0, correction = 0;
        for (double v : sorted) {
            double delta = (v-center)-mean;
            squares += delta*delta;
            correction += delta;
        }
        double sd = Math.sqrt((squares - correction*correction/n)/(n-1));
        return 4*1.06*Math.min(sd, iqr/1.34)*Math.pow(n, -.2);
    }

    private static double[] axis(double low, double high, int n) {
        if (!(low < high && Double.isFinite(high-low)))
            throw new IllegalArgumentException("Supply finite increasing grid limits on both axes");
        double[] grid = new double[n];
        grid[0] = low;
        double step = (high-low)/Math.max(1, n-1);
        for (int i=1; i<n; i++) {
            grid[i] = i==n-1 ? high : low + i*step;
            if (!(grid[i] > grid[i-1]))
                throw new IllegalArgumentException("Grid step is too small for the coordinate precision");
        }
        return grid;
    }

    private static void weights(double[] grid, double center, double scale, double[] into) {
        for (int i=0; i<grid.length; i++) {
            double u = (grid[i]-center)/scale;
            into[i] = PHI*Math.exp(-.5*u*u);
        }
    }

    /** Use a 25 by 25 grid, observed ranges and per-axis normal-reference bandwidths. */
    public static Grid estimate(double[] x, double[] y) {
        return estimate(x, y, 25, 25, null, null);
    }

    /**
     * Supply h as one shared or two axis bandwidths (four kernel standard deviations)
     * and limits as xmin,xmax,ymin,ymax. Null selects the corresponding automatic setting.
     * Every observation has unit weight, including repeats. No binning or truncation.
     */
    public static Grid estimate(double[] x, double[] y, int nx, int ny, double[] h, double[] limits) {
        if (x == null || y == null || x.length != y.length)
            throw new IllegalArgumentException("Provide paired x and y observations");
        if (nx < 1 || ny < 1 || nx > 16384 || ny > 16384 || (long)nx*ny > 4_000_000)
            throw new IllegalArgumentException("Use 1 to 16384 points per axis and at most 4000000 grid values");
        if (h != null && h.length != 1 && h.length != 2)
            throw new IllegalArgumentException("Use one or two bandwidths");
        if (limits != null && limits.length != 4)
            throw new IllegalArgumentException("Supply four grid limits");
        double[] xs = sorted(x), ys = sorted(y);
        int n = x.length;
        double hx = h == null ? automatic(xs) : h[0];
        double hy = h == null ? automatic(ys) : h[h.length-1];
        double sx = hx/4, sy = hy/4, divisor = n*sx*sy;
        if (!(sx > 0 && sy > 0 && divisor > 0 && Double.isFinite(divisor)))
            throw new IllegalArgumentException("Unusable bandwidth. Check spread, IQR and scale or set positive --h in grid mode");
        if (limits == null) limits = new double[]{xs[0],xs[n-1],ys[0],ys[n-1]};
        double[] gx = axis(limits[0], limits[1], nx), gy = axis(limits[2], limits[3], ny);
        double[][] z = new double[nx][ny];
        double[] wx = new double[nx], wy = new double[ny];
        // Stream the outer products to avoid observations-by-grid temporary matrices.
        for (int k=0; k<n; k++) {
            weights(gx,x[k],sx,wx);
            weights(gy,y[k],sy,wy);
            for (int i=0; i<nx; i++) {
                double w = wx[i];
                double[] row = z[i];
                for (int j=0; j<ny; j++) row[j] += w*wy[j];
            }
        }
        for (double[] row : z) for (int j=0; j<ny; j++) {
            row[j] /= divisor;
            if (!Double.isFinite(row[j])) throw new IllegalArgumentException("Density overflow. Rescale both axes");
        }
        return new Grid(gx,gy,z,hx,hy);
    }
}
