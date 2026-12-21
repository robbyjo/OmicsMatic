/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.math3.linear.*;

/** GLEANR's sample overlap adjustment on aligned symmetric trait estimates. */
final class GleanrOverlap {
    private GleanrOverlap() {}

    record Result(double[][] scaled, int[] groups, double[][] blocked, double gamma,
                  double[][] adjusted, double[][] whiteningInput, double[][] whitener, double minEigenvalue,
                  double residual, int coerced, int flipped, int retained) {}

    // stats::hclust's complete linkage retains the earlier cluster on merge.
    // Scan pairs in original lower-triangle column order, taking the first minimum.
    static int[] groups(double[][] c, double threshold) {
        int n=c.length;
        int[] ids=new int[n];
        double[][] distance=new double[n][n];
        boolean[] merged=new boolean[n];
        for (int i=0;i<n;i++) {
            ids[i]=i;
            for (int j=0;j<i;j++) distance[i][j]=distance[j][i]=1-Math.abs(c[i][j]);
        }
        while (true) {
            int left=-1, right=-1;
            double best=Double.POSITIVE_INFINITY;
            for (int i=0;i<n;i++) if (!merged[i])
                for (int j=i+1;j<n;j++) if (!merged[j] && distance[i][j]<best) {
                    best=distance[i][j];
                    left=i;
                    right=j;
                }
            if (left<0 || best>1-threshold) break;
            merged[right]=true;
            for (int k=0;k<n;k++) {
                if (ids[k]==right) ids[k]=left;
                if (!merged[k] && k!=left)
                    distance[k][left]=distance[left][k]=Math.max(distance[k][left],distance[k][right]);
            }
        }
        Map<Integer,Integer> labels=new LinkedHashMap<>();
        for (int i=0;i<n;i++) ids[i]=labels.computeIfAbsent(ids[i], k -> labels.size()+1);
        return ids;
    }

    static Result fit(double[][] c, double[][] se, double[] sd, double threshold) {
        int n=sd.length, coerced=0, flipped=0, retained=0;
        boolean largeSe=false;
        for (int i=0;i<n;i++) for (int j=0;j<i;j++) {
            if (Math.abs(c[i][j])>1 || Math.abs(c[j][i])>1) coerced++;
            if (se[i][j]>1 || se[j][i]>1) largeSe=true;
        }
        double[][] scaled=new double[n][n], blocked=new double[n][n];
        double[][] variance=new double[n][n];
        for (int i=0;i<n;i++) {
            scaled[i][i]=blocked[i][i]=1;
            for (int j=0;j<n;j++) if (i!=j) {
                double r=c[i][j], s=se[i][j];
                // readInCovariance multiplies the ENTIRE matrix by its old signs
                // when at least one absolute entry exceeded one. Retain this quirk.
                if (coerced!=0) {
                    if (r<0 && r>=-1) flipped++;
                    r=Math.abs(r)>1 ? Math.copySign(0.98,r) : Math.abs(r);
                }
                if (largeSe && s>1) s=0.98;
                double scale=1/(sd[i]*sd[j]);
                double value=r*scale, error=s*scale;
                if (!(scale>0) || !Double.isFinite(value) || !Double.isFinite(error)
                        || (r!=0 && value==0) || (s!=0 && error==0))
                    throw new IllegalArgumentException("Invalid scaling. Check the sample Z-score SDs and estimates");
                scaled[i][j]=value;
                variance[i][j]=error*error;
            }
        }
        int[] labels=groups(scaled,threshold);
        DoubleSummaryStatistics numerator=new DoubleSummaryStatistics(), denominator=new DoubleSummaryStatistics();
        for (int i=0;i<n;i++) for (int j=0;j<n;j++) {
            if (i==j || labels[i]!=labels[j] || scaled[i][j]==0) continue;
            blocked[i][j]=scaled[i][j];
            if (i>j || scaled[j][i]==0) retained++;
            numerator.accept(variance[i][j]);
            denominator.accept(scaled[i][j]*scaled[i][j]);
        }
        // Keep both triangles for the two sums. They may differ for reciprocal fits.
        double gamma=retained==0 ? Double.NaN : numerator.getSum()/denominator.getSum();
        if (retained!=0 && (!(gamma>=0 && gamma<=1) || !Double.isFinite(denominator.getSum())))
            throw new IllegalArgumentException("Strimmer gamma outside [0,1]. Verify the matched intercept standard errors");
        double[][] adjusted=new double[n][n];
        for (int i=0;i<n;i++) {
            adjusted[i][i]=1;
            if (retained!=0) for (int j=0;j<n;j++) if (i!=j) adjusted[i][j]=(1-gamma)*blocked[i][j];
        }
        // buildWhiteningMatrix uses Matrix::forceSymmetric (upper triangle).
        double[][] symmetric=new double[n][n];
        for (int i=0;i<n;i++) for (int j=i;j<n;j++) symmetric[i][j]=symmetric[j][i]=adjusted[i][j];
        RealMatrix a=new Array2DRowRealMatrix(symmetric,false);
        double min=Arrays.stream(new EigenDecomposition(a).getRealEigenvalues()).min().orElseThrow();
        if (!(min>=1e-8))
            throw new IllegalArgumentException("Adjusted matrix failed the positive-definiteness check. Inspect overlap and standard errors");
        // R solve(chol(C)) is the inverse upper factor, not the inverse covariance.
        RealMatrix upper=new CholeskyDecomposition(a,1e-14,0).getLT();
        RealMatrix w=new LUDecomposition(upper).getSolver().getInverse();
        RealMatrix check=w.transpose().multiply(a).multiply(w);
        double residual=0;
        for (int i=0;i<n;i++) for (int j=0;j<n;j++)
            residual=Math.max(residual,Math.abs(check.getEntry(i,j)-(i==j ? 1 : 0)));
        if (!(residual<=1e-7))
            throw new IllegalArgumentException("Whitening failed its numerical identity check. Verify the covariance conditioning");
        return new Result(scaled, labels, blocked, gamma, adjusted, symmetric, w.getData(), min, residual, coerced, flipped, retained);
    }
}
