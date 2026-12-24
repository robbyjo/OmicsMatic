/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import jdistlib.NegBinomial;
import jdistlib.ChiSquare;

/**
 * Unweighted full-rank DESeq2 1.52.0 GLMs with fixed dispersions and
 * multiplicative normalization factors. The design is reusable across rows.
 * Coefficients use log2 units, log likelihoods use natural log units.
 */
public final class Deseq2Fit {
    private static final double LN2 = Math.log(2);
    private static final double ROOT_RIDGE = 0.001 / LN2;
    private final double[][] x;
    private final int n, p;
    private final boolean intercept;
    private final double minMu;
    private final QR starting;

    public record Estimate(double[] beta, double[] se, double[] mu, double[] hat,
                           double logLikelihood, int iterations) {}
    public record Test(double statistic, int degreesFreedom, double pvalue) {}

    public Deseq2Fit(double[][] design, double minMu) {
        if (!(minMu>0 && Double.isFinite(minMu))) throw new IllegalArgumentException("Use a positive finite minmu");
        this.minMu = minMu;
        n = design.length;
        if (n==0 || design[0].length==0 || design[0].length>=n)
            throw new IllegalArgumentException("Supply a nonempty design with residual degrees of freedom");
        p = design[0].length;
        x = new double[n][];
        boolean ones = p==1;
        for (int i=0;i<n;i++) {
            if (design[i].length!=p) throw new IllegalArgumentException("Ragged design");
            x[i] = design[i].clone();
            for (double v : x[i]) if (!Double.isFinite(v))
                throw new IllegalArgumentException("Nonfinite design value");
            ones &= x[i][0]==1;
        }
        intercept = ones;
        starting = new QR(n,p);
        for (int i=0;i<n;i++) System.arraycopy(x[i],0,starting.a[i],0,p);
        starting.factor(true);
    }

    /** A numeric log2 contrast, including DESeq2's special handling of
     * nonempty features with zero counts in both sides of a comparison. */
    public record ContrastResult(double effect, double se, boolean zeroed) {}

    /** Bind numeric weights to the columns of this design, in order. */
    public Contrast contrast(double[] weights) {
        return new Contrast(weights);
    }

    public final class Contrast {
        private final double[] c;
        private final boolean[] included;

        private Contrast(double[] weights) {
            if (weights.length!=p) throw new IllegalArgumentException("Supply one contrast weight per design term");
            c=weights.clone();
            boolean positive=false, negative=false;
            for (double w : c) {
                if (!Double.isFinite(w)) throw new IllegalArgumentException("Supply finite contrast weights");
                positive |= w>0;
                negative |= w<0;
            }
            if (!positive && !negative)
                throw new IllegalArgumentException("Supply at least one nonzero contrast weight");
            // results.R contrastAllZeroNumeric uses X times a binary support
            // vector for mixed signs only. Signed design columns can cancel.
            included=positive && negative ? new boolean[n] : null;
            if (included!=null) {
                for (int i=0;i<n;i++) {
                    double sum=0;
                    for (int j=0;j<p;j++) if (c[j]!=0) sum+=x[i][j];
                    if (!Double.isFinite(sum)) throw new IllegalArgumentException("Check contrast design scale");
                    included[i]=sum!=0;
                }
            }
        }

        /** Use the same nonempty counts, factors and dispersion as the fitted
         * row. Recompute working weights from beta, including for optimizer
         * retries, as in getContrast with maxit=0 in DESeq2 1.52.0. */
        public ContrastResult evaluate(Estimate fit, int[] y, double[] factor, double dispersion) {
            if (fit.beta.length!=p || fit.mu.length!=n || y.length!=n || factor.length!=n ||
                    !(dispersion>0 && Double.isFinite(dispersion)))
                throw new IllegalArgumentException("Match contrast dimensions and fitted dispersion");
            boolean nonempty=false, zeroed=included!=null;
            for (int i=0;i<n;i++) {
                if (y[i]<0 || !(factor[i]>0 && Double.isFinite(factor[i])))
                    throw new IllegalArgumentException("Check contrast counts and normalization factors");
                nonempty |= y[i]>0;
                if (zeroed && included[i] && y[i]>0) zeroed=false;
            }
            if (!nonempty) throw new IllegalArgumentException("Exclude all-zero rows before testing contrasts");
            double effect=0;
            double[] b=new double[p], mu=new double[n];
            for (int j=0;j<p;j++) {
                b[j]=LN2*fit.beta[j];
                effect+=c[j]*fit.beta[j];
            }
            means(factor,b,mu,minMu);
            var qr=new QR(n+p,p);
            weighted(qr,y,factor,mu,dispersion,null);

            // R'R = X'WX + ridge. Solve R'R v = c, then compute the
            // sandwich SE as ||sqrt(W) X v|| / ln(2), retaining covariance.
            double[] u=new double[p], v=new double[p];
            for (int j=0;j<p;j++) {
                double z=c[j];
                for (int k=0;k<j;k++) z-=qr.a[k][j]*u[k];
                u[j]=z/qr.diagonal[j];
            }
            qr.backsolve(u,v);
            double se=0;
            for (int i=0;i<n;i++) {
                double z=0;
                for (int j=0;j<p;j++) z+=x[i][j]*v[j];
                se=Math.hypot(se,z*Math.sqrt(mu[i]/(1+dispersion*mu[i])));
            }
            se/=LN2;
            if (!(Double.isFinite(effect) && Double.isFinite(se) && se>0))
                throw new ArithmeticException("Check contrast weight scale and variance");
            return new ContrastResult(zeroed ? 0 : effect,se,zeroed);
        }
    }

    /** Check column spaces independently of coefficient names. */
    public int nestedDegreesFreedom(Deseq2Fit reduced) {
        if (reduced.n!=n || reduced.p>=p || reduced.minMu!=minMu)
            throw new IllegalArgumentException("Match samples and minmu and supply a smaller reduced design");
        double[] v = new double[n];
        for (int j=0;j<reduced.p;j++) {
            for (int i=0;i<n;i++) v[i]=reduced.x[i][j];
            double length = norm(v,0);
            starting.rotate(v);
            if (norm(v,p) > 1e-9*length)
                throw new IllegalArgumentException("Reduced column "+(j+1)+" is outside the full design column space");
        }
        return p-reduced.p;
    }

    /** Compare already fitted nested models. Retain even a negative likelihood gain. */
    public static Test likelihoodRatio(Estimate full, Estimate reduced, int df) {
        if (df<1 || full.beta.length-reduced.beta.length!=df || full.mu.length!=reduced.mu.length)
            throw new IllegalArgumentException("Inconsistent nested models");
        double statistic = 2*(full.logLikelihood-reduced.logLikelihood);
        if (!Double.isFinite(statistic)) throw new ArithmeticException("Nonfinite likelihood gain");
        return new Test(statistic,df,statistic<=0 ? 1 : ChiSquare.cumulative(statistic,df,false,false));
    }

    /** Exclude all-zero features before fitting and restore them in the testing family. */
    public Estimate fit(int[] y, double[] factor, double dispersion) {
        if (y.length!=n || factor.length!=n || !(dispersion>0 && Double.isFinite(dispersion))
                || !Double.isFinite(1/dispersion))
            throw new IllegalArgumentException("Match sample counts and supply a positive finite dispersion");
        double[] response = new double[n+p];
        double mean = 0;
        for (int i=0;i<n;i++) {
            if (y[i]<0 || !(factor[i]>0 && Double.isFinite(factor[i])))
                throw new IllegalArgumentException("Require nonnegative counts and finite positive normalization factors");
            double normalized = y[i]/factor[i];
            mean += normalized/n;
            response[i] = Math.log(normalized+0.1);
        }
        if (!(mean>0 && Double.isFinite(mean))) throw new IllegalArgumentException("All-zero or nonfinite normalized row");
        if (intercept) return intercept(y,factor,dispersion,mean);

        double[] b = new double[p], mu = new double[n];
        starting.solve(response,b);
        means(factor,b,mu,minMu);
        var qr = new QR(n+p,p);
        double previous = 0;
        for (int iteration=1;iteration<=100;iteration++) {
            weighted(qr,y,factor,mu,dispersion,response);
            qr.solve(response,b);
            for (double value : b) if (!Double.isFinite(value) || Math.abs(value)>30)
                throw retry("Unstable coefficient");
            means(factor,b,mu,minMu);
            double dev = -2*likelihood(y,mu,dispersion);
            if (iteration>1 && iteration<100 && Math.abs(dev-previous)/(Math.abs(dev)+0.1)<1e-8) {
                weighted(qr,y,factor,mu,dispersion,null);
                double[] se = new double[p], hat = new double[n];
                qr.uncertainty(x,mu,dispersion,se,hat);
                // Only iterative means, SEs and leverage use the minmu floor.
                means(factor,b,mu,0);
                for (int j=0;j<p;j++) b[j] /= LN2;
                return new Estimate(b,se,mu,hat,likelihood(y,mu,dispersion),iteration);
            }
            previous = dev;
        }
        throw retry("Did not converge in fewer than 100 updates");
    }

    private static ArithmeticException retry(String reason) {
        return new ArithmeticException(reason+". Use the original DESeq2 workflow with its optimizer for this testing family");
    }

    private Estimate intercept(int[] y, double[] factors, double alpha, double mean) {
        double b = Math.log(mean)/LN2;
        double[] mu = new double[n], h = new double[n];
        double total = 0;
        for (int i=0;i<n;i++) {
            mu[i] = factors[i]*Math.pow(2,b);
            h[i] = 1/(1/mu[i]+alpha);
            total += h[i];
        }
        if (!(total>0 && Double.isFinite(total))) throw retry("Invalid intercept fit");
        for (int i=0;i<n;i++) h[i] /= total;
        return new Estimate(new double[]{b},new double[]{1/Math.sqrt(total)/LN2},mu,h,likelihood(y,mu,alpha),1);
    }

    private void means(double[] factor, double[] b, double[] mu, double floor) {
        for (int i=0;i<n;i++) {
            double eta = 0;
            for (int j=0;j<p;j++) eta += x[i][j]*b[j];
            mu[i] = Math.max(floor,factor[i]*Math.exp(eta));
            if (!(mu[i]>0 && Double.isFinite(mu[i]))) throw retry("Invalid fitted mean");
        }
    }

    private static double likelihood(int[] y, double[] mu, double alpha) {
        double sum=0;
        for (int i=0;i<y.length;i++) sum += NegBinomial.density_mu(y[i],1/alpha,mu[i],true);
        if (!Double.isFinite(sum)) throw retry("Invalid negative-binomial log likelihood");
        return sum;
    }

    private void weighted(QR qr,int[] y,double[] factor,double[] mu,double alpha,double[] z) {
        for (int i=0;i<n;i++) {
            double s = Math.sqrt(mu[i]/(1+alpha*mu[i]));
            for (int j=0;j<p;j++) qr.a[i][j] = s*x[i][j];
            if (z!=null) z[i] = s*(Math.log(mu[i]/factor[i])+(y[i]-mu[i])/mu[i]);
        }
        for (int j=0;j<p;j++) {
            Arrays.fill(qr.a[n+j],0);
            qr.a[n+j][j] = ROOT_RIDGE;
            if (z!=null) z[n+j]=0;
        }
        qr.factor(false);
    }

    private static double norm(double[] v,int start) {
        double s=0;
        for (int i=start;i<v.length;i++) s=Math.hypot(s,v[i]);
        return s;
    }

    /** Economy Householder QR. For a weighted solve, factor the augmented
     * design including all ridge rows. Reuse its triangular factor for the
     * leverages and covariance, without forming an n by n hat matrix. */
    private static final class QR {
        final double[][] a;
        final double[] diagonal;
        final int m, p;

        QR(int m,int p) {
            this.m=m;
            this.p=p;
            a=new double[m][p];
            diagonal=new double[p];
        }

        void factor(boolean checkRank) {
            double[] lengths = new double[p];
            if (checkRank) {
                for (double[] row : a) for (int j=0;j<p;j++) lengths[j] = Math.hypot(lengths[j],row[j]);
            }
            for (int j=0;j<p;j++) {
                double s=0;
                for (int i=j;i<m;i++) s = Math.hypot(s,a[i][j]);
                if (!Double.isFinite(s) || s==0 || (checkRank && s<1e-7*lengths[j]))
                    throw new IllegalArgumentException("Rank-deficient or numerically unstable design at column "+(j+1));
                s = Math.copySign(s,a[j][j]);
                diagonal[j] = -s;
                for (int i=j;i<m;i++) a[i][j] /= s;
                a[j][j] += 1;
                for (int k=j+1;k<p;k++) {
                    double t=0;
                    for (int i=j;i<m;i++) t += a[i][j]*a[i][k];
                    t /= a[j][j];
                    for (int i=j;i<m;i++) a[i][k] -= t*a[i][j];
                }
            }
        }

        void rotate(double[] v) {
            for (int j=0;j<p;j++) {
                double t=0;
                for (int i=j;i<m;i++) t+=a[i][j]*v[i];
                t/=a[j][j];
                for (int i=j;i<m;i++) v[i]-=t*a[i][j];
            }
        }

        void solve(double[] v,double[] b) {
            rotate(v);
            backsolve(v,b);
        }

        void backsolve(double[] v,double[] b) {
            for (int j=p-1;j>=0;j--) {
                double value=v[j];
                for (int k=j+1;k<p;k++) value -= a[j][k]*b[k];
                b[j] = value/diagonal[j];
            }
        }

        void uncertainty(double[][] x,double[] mu,double alpha,double[] se,double[] hat) {
            double[] u=new double[p], v=new double[p];
            for (int i=0;i<x.length;i++) {
                double s = Math.sqrt(mu[i]/(1+alpha*mu[i]));
                // R' u = sqrt(w_i) x_i. Then h_i = u'u and the sandwich
                // covariance is the sum of outer products of R^-1 u.
                for (int j=0;j<p;j++) {
                    double value = s*x[i][j];
                    for (int k=0;k<j;k++) value -= a[k][j]*u[k];
                    u[j] = value/diagonal[j];
                    hat[i] += u[j]*u[j];
                }
                backsolve(u,v);
                for (int j=0;j<p;j++) se[j]+=v[j]*v[j];
            }
            for (int j=0;j<p;j++) {
                se[j] = Math.sqrt(se[j])/LN2;
                if (!(se[j]>0 && Double.isFinite(se[j]))) throw retry("Invalid coefficient variance");
            }
        }
    }
}
