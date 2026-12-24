/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.T;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.QRDecomposition;

/** Tissue-specific, untransformed PI on ALT count with optional numeric adjustment. */
final class RetentionRegression {
    private RetentionRegression() {}

    record Fit(int n, int df, double beta, double se, double t, double p, double logP, String status) {}

    private static Fit rejected(int n, int df, String reason) {
        return new Fit(n,df,Double.NaN,Double.NaN,Double.NaN,Double.NaN,Double.NaN,reason);
    }

    // Relative column tolerance in the ordered design used by R lm.fit.
    private static final double RANK_TOLERANCE = 1e-7;

    /** Missing values are NaN. A failed fit reports df for the requested full model. */
    static Fit fit(double[] y, double[] g, double[][] cov) {
        if (y.length!=g.length || (cov!=null && cov.length!=y.length))
            throw new IllegalArgumentException("Match the PI, genotype and covariate sample counts");
        if (cov!=null && cov.length>0 && cov[0]==null)
            throw new IllegalArgumentException("Missing covariate row");
        int k=cov==null || cov.length==0 ? 0 : cov[0].length;
        int[] rows=k==0 ? null : new int[y.length];
        int n=0;
        double meanY=0, sumG=0, maxY=0, minY=Double.POSITIVE_INFINITY, highY=Double.NEGATIVE_INFINITY;
        double minG=Double.POSITIVE_INFINITY, highG=Double.NEGATIVE_INFINITY;
        for (int i=0;i<y.length;i++) {
            if (cov!=null && (cov[i]==null || cov[i].length!=k))
                throw new IllegalArgumentException("Covariate rows must have equal width");
            if (Double.isInfinite(y[i]) || Double.isInfinite(g[i]))
                throw new IllegalArgumentException("Expected finite PI and genotype values or NaN");
            boolean missing=Double.isNaN(y[i]) || Double.isNaN(g[i]);
            for (int j=0;j<k;j++) {
                if (Double.isInfinite(cov[i][j])) throw new IllegalArgumentException("Infinite covariate");
                missing |= Double.isNaN(cov[i][j]);
            }
            if (missing) continue;
            if (k>0) rows[n]=i;
            n++;
            meanY+=(y[i]-meanY)/n;
            sumG+=g[i];
            maxY=Math.max(maxY,Math.abs(y[i]));
            minY=Math.min(minY,y[i]); highY=Math.max(highY,y[i]);
            minG=Math.min(minG,g[i]); highG=Math.max(highG,g[i]);
        }
        int df=n-k-2;
        if (df<1) return rejected(n,df,"insufficient_df");
        if (minY==highY) return rejected(n,df,"constant_pi");
        if (minG==highG) return rejected(n,df,"constant_genotype");
        if (k>0) return adjusted(y,g,cov,rows,n,k,df,maxY);

        // The primary model is the hot loop. Center first and accumulate actual
        // squared residuals to avoid subtracting nearly equal sums of squares.
        double meanG=sumG/n, xx=0, xy=0;
        for (int i=0;i<y.length;i++) if (!Double.isNaN(y[i]) && !Double.isNaN(g[i])) {
            double x=g[i]-meanG;
            xx+=x*x;
            xy+=x*(y[i]-meanY);
        }
        double beta=xy/xx, rss=0;
        for (int i=0;i<y.length;i++) if (!Double.isNaN(y[i]) && !Double.isNaN(g[i])) {
            double residual=(y[i]-meanY)-beta*(g[i]-meanG);
            rss+=residual*residual;
        }
        return inference(n,df,beta,Math.sqrt(xx),Math.sqrt(rss),maxY);
    }

    private static Fit adjusted(double[] y,double[] g,double[][] cov,int[] rows,
                                int n,int k,int df,double maxY) {
        // QR of [intercept, covariates, genotype, PI]. Genotype is last among
        // predictors, so the last two diagonals give its residualized norm and
        // the residual norm of the entire model. No explicit inverse is needed.
        int geno=k+1, response=geno+1;
        double[][] a=new double[n][response+1];
        double[] norms=new double[response];
        for (int j=0;j<k;j++) {
            double scale=0;
            for (int i=0;i<n;i++) scale=Math.max(scale,Math.abs(cov[rows[i]][j]));
            if (scale==0) return rejected(n,df,"singular_covariates");
            for (int i=0;i<n;i++) a[i][j+1]=cov[rows[i]][j]/scale;
        }
        for (int i=0;i<n;i++) {
            a[i][0]=1;
            a[i][geno]=g[rows[i]];
            a[i][response]=y[rows[i]];
            for (int j=0;j<response;j++) norms[j]+=a[i][j]*a[i][j];
        }
        var r=new QRDecomposition(new Array2DRowRealMatrix(a,false)).getR();
        for (int j=0;j<response;j++) {
            double diagonal=Math.abs(r.getEntry(j,j));
            if (!Double.isFinite(diagonal)) return rejected(n,df,"numerical_failure");
            if (diagonal==0 || diagonal<RANK_TOLERANCE*Math.sqrt(norms[j]))
                return rejected(n,df,j==geno?"aliased_genotype":"singular_covariates");
        }
        double beta=r.getEntry(geno,response)/r.getEntry(geno,geno);
        return inference(n,df,beta,Math.abs(r.getEntry(geno,geno)),Math.abs(r.getEntry(response,response)),maxY);
    }

    private static Fit inference(int n,int df,double beta,double genotypeNorm,double residualNorm,double maxY) {
        double sigma=residualNorm/Math.sqrt(df);
        if (!Double.isFinite(sigma) || !Double.isFinite(beta) || !(genotypeNorm>0))
            return rejected(n,df,"numerical_failure");
        // Suppress numerically exact fits instead of reporting an artificial lead.
        if (sigma<=64*Math.ulp(maxY)) return rejected(n,df,"perfect_fit");
        double se=sigma/genotypeNorm;
        double t=beta/se;
        if (!(se>0) || !Double.isFinite(se) || !Double.isFinite(t)) return rejected(n,df,"numerical_failure");
        double logP=Math.min(0,Math.log(2)+T.cumulative(Math.abs(t),df,false,true));
        if (!Double.isFinite(logP)) return rejected(n,df,"numerical_failure");
        return new Fit(n,df,beta,se,t,Math.exp(logP),logP,"ok");
    }
}
