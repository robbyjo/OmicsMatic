/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.settest;

import org.netlib.blas.Dgemm;
import org.netlib.lapack.Dlamch;
import org.netlib.lapack.Dsyevr;
import org.netlib.util.intW;

/** Reproduces the two symmetric factorizations in the unweighted Pascal sum test. */
final class PascalSpectrum {
    private record Decomposition(double[] values, double[] vectors) {}
    private static final double SAFE_MINIMUM = Dlamch.dlamch("Safe minimum");

    private PascalSpectrum() {}

    static double[] eigenvalues(double[][] ld) {
        int n = ld.length;
        double[] upper = new double[Math.multiplyExact(n,n)];
        for (int col=0; col<n; col++)
            for (int row=0; row<=col; row++)
                upper[col*n+row] = ld[row][col];
        Decomposition initial = decompose(upper,n);
        double largest = initial.values[n-1];
        if (initial.values[0] < -1e-10*Math.max(1,largest))
            throw new IllegalArgumentException("LD is not positive semidefinite");
        // The historical application forms Gamma = U diag(sqrt(max(lambda,0)))
        // and then eigendecomposes Gamma' Gamma, even with identity SNP weights.
        // This extra factorization affects roundoff and extreme-tail diagnostics.
        double[] gamma = initial.vectors;
        double[] transpose = new double[upper.length];
        for (int col=0; col<n; col++) {
            double scale = Math.sqrt(Math.max(0,initial.values[col]));
            for (int row=0; row<n; row++) {
                gamma[col*n+row] *= scale;
                transpose[row*n+col] = gamma[col*n+row];
            }
        }
        double[] gram = new double[upper.length];
        Dgemm.dgemm("N","N",n,n,n,1,transpose,0,n,gamma,0,n,0,gram,0,n);
        return decompose(gram,n).values;
    }

    private static Decomposition decompose(double[] upper, int n) {
        double[] values = new double[n], vectors = new double[upper.length];
        int[] support = new int[2*n];
        double[] workspaceSize = new double[1];
        int[] integerSize = new int[1];
        intW count = new intW(0), info = new intW(0);
        Dsyevr.dsyevr("V","A","U",n,upper,0,n,0,0,0,0,SAFE_MINIMUM,count,
                values,0,vectors,0,n,support,0,workspaceSize,0,-1,integerSize,0,-1,info);
        if (info.val!=0)
            throw new IllegalArgumentException("DSYEVR workspace query failed with status "+info.val);
        double[] work = new double[(int)workspaceSize[0]];
        int[] integers = new int[integerSize[0]];
        Dsyevr.dsyevr("V","A","U",n,upper,0,n,0,0,0,0,SAFE_MINIMUM,count,
                values,0,vectors,0,n,support,0,work,0,work.length,integers,0,integers.length,info);
        if (info.val!=0 || count.val!=n)
            throw new IllegalArgumentException("DSYEVR did not return all "+n+" eigenvalues (status "+info.val+")");
        return new Decomposition(values,vectors);
    }
}
