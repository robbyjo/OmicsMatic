/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.apache.commons.math3.linear.*;

/** Online augmentation, decomposition and Procrustes for one independent observation. */
final class OadpProjection {
    private OadpProjection() {}
    record Result(double[] coordinates, double rho, double gap, double conditionRatio) {}

    static void validate(double[] d) throws IOException {
        if (d.length==0) throw new IOException("Supply at least one principal component");
        for (int j=0;j<d.length;j++) {
            if (!Double.isFinite(d[j]) || d[j]<=0 || (j>0 && d[j]>d[j-1]))
                throw new IOException("Supply positive, finite singular values in descending order");
        }
    }

    static Result adjust(double[] d,double[] scores,double norm2) throws IOException {
        validate(d);
        int k=d.length;
        if (scores.length!=k || !Double.isFinite(norm2) || norm2<0)
            throw new IOException("Check the number of scores and the squared norm of the full standardized row");
        double scoreNorm=0;
        for (double x:scores) scoreNorm=Math.hypot(scoreNorm,x);
        double norm=Math.sqrt(norm2);
        if (!Double.isFinite(scoreNorm) || scoreNorm>norm*(1+1e-10))
            throw new IOException("Score norm exceeds row norm. Check scale, loadings and all input columns");

        // Divide the entire augmented Gram matrix by scale^2 to limit overflow.
        double scale=Math.max(d[0],norm);
        double[][] gram=new double[k+1][k+1];
        for (int j=0;j<k;j++) {
            double a=d[j]/scale;
            gram[j][j]=a*a;
            gram[j][k]=gram[k][j]=a*(scores[j]/scale);
        }
        gram[k][k]=(norm/scale)*(norm/scale);
        var ev=new EigenDecomposition(new Array2DRowRealMatrix(gram,false));
        double[] lambda=ev.getRealEigenvalues();
        double gap=(lambda[k-1]-lambda[k])/lambda[0];
        double tol=64.0*(k+1)*Math.ulp(1.0);
        if (!(lambda[k-1]>0) || !(gap>tol))
            throw new IOException("No unique retained subspace at this precision. Check the spectrum or change the retained dimension");
        if (lambda[k]<-1e-10*lambda[0])
            throw new IOException("Inconsistent augmented Gram matrix. Check norm2 and principal component scores");

        // Orthogonal map from the retained augmented coordinates to the reference axes.
        double[][] cross=new double[k][k];
        double[] last=new double[k];
        double denominator=0;
        for (int j=0;j<k;j++) {
            double root=Math.sqrt(lambda[j]);
            var v=ev.getEigenvector(j);
            last[j]=v.getEntry(k)*root;
            for (int i=0;i<k;i++) {
                double ref=v.getEntry(i)*root;
                denominator+=ref*ref;
                cross[i][j]=(d[i]/scale)*ref;
            }
        }
        var svd=new SingularValueDecomposition(new Array2DRowRealMatrix(cross,false));
        var sigma=svd.getSingularValues();
        double ratio=sigma[k-1]/sigma[0];
        if (!(ratio>tol) || !(denominator>0))
            throw new IOException("The Procrustes rotation is not unique. Review the retained axes and observation");
        double sum=0;
        for (double s:sigma) sum+=s;
        double rho=sum/denominator;
        double[] answer=svd.getU().operate(svd.getVT().operate(last));
        for (int i=0;i<k;i++) {
            answer[i]*=rho;
            answer[i]*=scale;
            if (!Double.isFinite(answer[i])) throw new IOException("Projection overflow. Rescale the data");
        }
        return new Result(answer,rho,gap,ratio);
    }
}
