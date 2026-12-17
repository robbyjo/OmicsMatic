/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/**
 * Probability prediction from a precomputed RBF kernel row in scikit-learn 0.24.1.
 * Numerical reference: scikit-learn c6512929fbee7232949c0f18cfb28cf3b5959df9,
 * sklearn/svm/src/libsvm/svm.cpp (Chang and Lin), libsvm_helper.c and svm/_base.py.
 * Implements pairwise calibration and the second coupling algorithm of Wu, Lin and Weng.
 */
final class SnvSvm {
    private SnvSvm() {}

    /**
     * Kernels follow support_vectors_ order. Supply n_support_, row-major public
     * dual_coef_, public intercept_, _probA and _probB. Outputs follow classes_ order.
     */
    static double[] predict(double[] kernels,int[] supportCounts,double[] dual,
                            double[] intercept,double[] probA,double[] probB) {
        if (kernels==null || supportCounts==null || dual==null || intercept==null || probA==null || probB==null)
            throw new IllegalArgumentException("Missing SVC parameter array");
        int classes=supportCounts.length, n=kernels.length;
        long pairs=(long)classes*(classes-1)/2;
        if (classes<2 || pairs!=intercept.length || pairs!=probA.length || pairs!=probB.length
                || (long)(classes-1)*n!=dual.length)
            throw new IllegalArgumentException("Inconsistent SVC class, coefficient or calibration dimensions");
        int[] start=new int[classes+1];
        for (int i=0;i<classes;i++) {
            if (supportCounts[i]<=0 || supportCounts[i]>n-start[i])
                throw new IllegalArgumentException("Invalid SVC support count");
            start[i+1]=start[i]+supportCounts[i];
        }
        if (start[classes]!=n) throw new IllegalArgumentException("SVC kernel row does not match support counts");
        for (double value:kernels) {
            if (!(value>=0 && value<=1)) throw new IllegalArgumentException("RBF kernels must be in [0,1]");
        }

        // One contribution to the symmetric coupling matrix per class pair.
        // Accumulate in class order to preserve the reference summation order.
        double[][] q=new double[classes][classes];
        int pair=0;
        for (int i=0;i<classes;i++) {
            for (int j=i+1;j<classes;j++,pair++) {
                double margin=0;
                for (int s=start[i];s<start[i+1];s++) margin+=kernels[s]*dual[(j-1)*n+s];
                for (int s=start[j];s<start[j+1];s++) margin+=kernels[s]*dual[i*n+s];
                margin+=intercept[pair];
                if (!Double.isFinite(margin) || !Double.isFinite(probA[pair]) || !Double.isFinite(probB[pair]))
                    throw new IllegalArgumentException("Nonfinite SVC margin or calibration parameter");
                // Only binary public coefficients have their sign reversed by sklearn.
                if (classes==2) margin=-margin;
                double z=probA[pair]*margin+probB[pair];
                double tail=Math.exp(-Math.abs(z));
                double probability=(z>=0?tail:1)/(1+tail);
                double first=Math.max(1e-7,Math.min(1-1e-7,probability));
                double second=1-first;
                q[i][i]+=second*second;
                q[j][j]+=first*first;
                q[i][j]=q[j][i]=-first*second;
            }
        }
        return couple(q);
    }

    private static double[] couple(double[][] q) {
        int k=q.length;
        double[] p=new double[k], gradient=new double[k];
        Arrays.fill(p,1.0/k);
        for (int sweep=0;sweep<Math.max(100,k);sweep++) {
            // Recompute Qp and p'Qp after each sweep to bound rounding drift.
            double loss=0;
            for (int row=0;row<k;row++) {
                double g=0;
                for (int col=0;col<k;col++) g+=q[row][col]*p[col];
                gradient[row]=g;
                loss+=p[row]*g;
            }
            double residual=0;
            for (double g:gradient) residual=Math.max(residual,Math.abs(g-loss));
            if (residual<.005/k) return p;
            for (int i=0;i<k;i++) {
                double step=(loss-gradient[i])/q[i][i];
                double normalizer=1+step;
                p[i]+=step;
                loss=(loss+step*(step*q[i][i]+2*gradient[i]))/normalizer/normalizer;
                for (int j=0;j<k;j++) {
                    gradient[j]=(gradient[j]+step*q[i][j])/normalizer;
                    p[j]/=normalizer;
                }
            }
        }
        // The pinned libsvm returns the last iterate at its iteration limit.
        return p;
    }
}
