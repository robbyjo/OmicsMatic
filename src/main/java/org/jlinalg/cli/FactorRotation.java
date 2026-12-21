/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.Comparator;
import org.apache.commons.math3.linear.*;

/** Kaiser-normalized varimax and fourth-power promax with aligned factor correlations. */
record FactorRotation(RealMatrix pattern, RealMatrix phi) {
    static FactorRotation rotate(RealMatrix raw, String rotation) {
        int k = raw.getColumnDimension();
        RealMatrix load = raw;
        RealMatrix corr = MatrixUtils.createRealIdentityMatrix(k);
        if (k > 1 && !rotation.equals("none")) {
            load = varimax(raw);
            if (rotation.equals("promax")) {
                RealMatrix target = load.copy();
                for (int i = 0; i < load.getRowDimension(); i++)
                    for (int j = 0; j < k; j++) {
                        double l = load.getEntry(i, j);
                        target.setEntry(i, j, Math.copySign(Math.pow(l, 4), l));
                    }
                var solver = new QRDecomposition(load, 1e-12).getSolver();
                if (!solver.isNonSingular()) throw new IllegalArgumentException("Rank-deficient promax design");
                RealMatrix t = solver.solve(target);
                var inverse = new LUDecomposition(t, 1e-12).getSolver();
                if (!inverse.isNonSingular()) throw new IllegalArgumentException("Singular promax rotation");
                RealMatrix inv = inverse.getInverse();
                RealMatrix covariance = inv.multiply(inv.transpose());
                RealMatrix scale = MatrixUtils.createRealIdentityMatrix(k);
                for (int j = 0; j < k; j++) {
                    double sd = Math.sqrt(covariance.getEntry(j, j));
                    if (!(sd > 0) || !Double.isFinite(sd))
                        throw new IllegalArgumentException("Invalid promax scale");
                    t.setColumnVector(j, t.getColumnVector(j).mapMultiply(sd));
                    scale.setEntry(j, j, 1 / sd);
                }
                load = load.multiply(t);
                corr = scale.multiply(covariance).multiply(scale);
            }
        }
        // Permutations and sign changes must act on both axes of Phi.
        Integer[] order = new Integer[k];
        double[] ss = new double[k];
        for (int j = 0; j < k; j++) {
            order[j] = j;
            var column = load.getColumnVector(j);
            ss[j] = column.dotProduct(column);
        }
        Arrays.sort(order, Comparator.comparingDouble((Integer j) -> ss[j]).reversed());
        RealMatrix permutation = MatrixUtils.createRealMatrix(k, k);
        for (int j = 0; j < k; j++)
            permutation.setEntry(order[j], j, Arrays.stream(load.getColumn(order[j])).sum() < 0 ? -1 : 1);
        return new FactorRotation(load.multiply(permutation),
                permutation.transpose().multiply(corr).multiply(permutation));
    }

    private static RealMatrix varimax(RealMatrix raw) {
        int p = raw.getRowDimension(), k = raw.getColumnDimension();
        RealMatrix x = raw.copy();
        for (int i = 0; i < p; i++) {
            var row = raw.getRowVector(i);
            if (!(row.getNorm() > 0)) throw new IllegalArgumentException("Zero loading row in varimax");
            x.setRowVector(i, row.unitVector());
        }
        RealMatrix t = MatrixUtils.createRealIdentityMatrix(k);
        double previous = 0;
        for (int iteration = 0; iteration < 1000; iteration++) {
            RealMatrix z = x.multiply(t);
            for (int j = 0; j < k; j++) {
                var values = z.getColumnVector(j);
                double meanSquare = values.dotProduct(values) / p;
                for (int i = 0; i < p; i++) {
                    double a = values.getEntry(i);
                    z.setEntry(i, j, a * (a * a - meanSquare));
                }
            }
            var svd = new SingularValueDecomposition(x.transpose().multiply(z));
            t = svd.getU().multiply(svd.getVT());
            double value = Arrays.stream(svd.getSingularValues()).sum();
            if (value < previous * 1.00001) return raw.multiply(t);
            previous = value;
        }
        throw new IllegalArgumentException("Varimax failed to converge. Review the requested factor count");
    }
}
