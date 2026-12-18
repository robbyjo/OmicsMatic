/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.LinkedHashMap;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.DecompositionSolver;
import org.apache.commons.math3.linear.LUDecomposition;

/**
 * Isotope impurity correction described by Ferretti et al. (2025), doi:10.1021/acs.jproteome.4c00869.
 * The paper describes a later method than P144's MaxQuant 1.6.14.0. Equivalence to that release
 * has not been established.
 */
final class MaxQuantCorrection {
    private static final int MAX_CHANNELS = 32;
    private static final int CACHE_LIMIT = 256;

    private record Factor(int[] channels, DecompositionSolver solver) {}
    private final double[][] response;
    private final LinkedHashMap<Integer,Factor> cache = new LinkedHashMap<>(16,0.75f,true);

    /** Observed channels are rows, true reporter channels are columns, in the same order. */
    MaxQuantCorrection(double[][] weights) {
        this(weights,true);
    }

    /** P144 emissions are already scaled by source including out-of-panel impurities. */
    static MaxQuantCorrection fromEmissions(double[][] response) {
        return new MaxQuantCorrection(response,false);
    }

    private MaxQuantCorrection(double[][] weights,boolean normalizeRows) {
        if (weights == null || weights.length == 0 || weights.length > MAX_CHANNELS)
            throw new IllegalArgumentException("Supply a response matrix for 1 through 32 channels");
        int n = weights.length;
        response = new double[n][n];
        for (int i = 0; i < n; i++) {
            double[] row = weights[i];
            if (row == null || row.length != n)
                throw new IllegalArgumentException("Expected a square response matrix");
            double largest = 0;
            for (double x : row) {
                if (!Double.isFinite(x) || x < 0)
                    throw new IllegalArgumentException("Response weights must be finite and nonnegative");
                largest = Math.max(largest,x);
            }
            if (largest == 0)
                throw new IllegalArgumentException("Empty response row for channel " + i);
            if (!normalizeRows) {
                response[i] = row.clone();
                continue;
            }
            // Compute each row sum in scaled units to avoid overflow on finite weights.
            double total = 0;
            for (int j = 0; j < n; j++) {
                response[i][j] = row[j] / largest;
                total += response[i][j];
            }
            for (int j = 0; j < n; j++) response[i][j] /= total;
        }
    }

    /** Solve only on strictly positive observations. Excluded channels retain zero. */
    double[] correct(double[] observed) {
        if (observed == null || observed.length != response.length)
            throw new IllegalArgumentException("Provide one observation per reporter channel");
        int mask = 0;
        for (int i = 0; i < observed.length; i++) {
            if (!Double.isFinite(observed[i]) || observed[i] < 0)
                throw new IllegalArgumentException("Reporter intensities must be finite and nonnegative");
            if (observed[i] > 0) mask |= 1 << i;
        }
        double[] corrected = new double[observed.length];
        if (mask == 0) return corrected;
        Factor factor = factor(mask);
        int[] channels = factor.channels();
        double[] y = new double[channels.length];
        for (int i = 0; i < channels.length; i++) y[i] = observed[channels[i]];
        var x = factor.solver().solve(new ArrayRealVector(y,false));
        for (int i = 0; i < channels.length; i++) {
            double value = x.getEntry(i);
            if (!Double.isFinite(value))
                throw new IllegalArgumentException("Correction overflow. Check intensities and response weights");
            // Clip once after solving. Do not remove these channels and refit.
            corrected[channels[i]] = Math.max(0,value);
        }
        return corrected;
    }

    /** Reuse the factorization across spectra sharing a pattern of nonzero channels. */
    private synchronized Factor factor(int mask) {
        Factor previous = cache.get(mask);
        if (previous != null) return previous;
        int n = Integer.bitCount(mask);
        int[] channels = new int[n];
        for (int i = 0, k = 0; i < response.length; i++)
            if ((mask & (1 << i)) != 0) channels[k++] = i;

        // Take the principal submatrix of the already normalized response without rescaling it.
        double[][] active = new double[n][n];
        double largest = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                active[i][j] = response[channels[i]][channels[j]];
                largest = Math.max(largest,active[i][j]);
            }
        }
        double tolerance = Math.max(Double.MIN_VALUE, n * Math.ulp(1.0) * largest);
        var solver = new LUDecomposition(new Array2DRowRealMatrix(active,false),tolerance).getSolver();
        if (!solver.isNonSingular())
            throw new IllegalArgumentException("Singular response for the observed channels. Check the lot matrix");
        Factor result = new Factor(channels,solver);
        if (cache.size() >= CACHE_LIMIT) cache.remove(cache.keySet().iterator().next());
        cache.put(mask,result);
        return result;
    }
}
