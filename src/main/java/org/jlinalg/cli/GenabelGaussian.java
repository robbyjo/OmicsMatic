/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;

/** Profile maximum likelihood for one Gaussian additive relationship component. */
final class GenabelGaussian {
    private static final double LIMIT=1e-8;
    private final int n, p;
    private final double[] eigen, rotatedY, y;
    private final RealMatrix vectors, x, rotatedX;
    private final double sampleVariance;
    private final List<String> warnings;
    record Fit(double h, double variance, double minimum, double[] beta) {}
    record Residuals(double[] raw, double[] environmental, double[] grammarPlus) {}

    GenabelGaussian(double[][] relationship, double[][] design, double[] phenotype, List<String> warnings) throws IOException {
        this.warnings=warnings;
        n=phenotype.length;
        y=phenotype;
        x=new Array2DRowRealMatrix(design,false);
        p=x.getColumnDimension();
        if (n<=p || new SingularValueDecomposition(x).getRank()!=p)
            throw new VariantScoreAnalysis.Unavailable("Insufficient complete observations or rank-deficient fixed-effect design");
        var sd=new org.apache.commons.math3.stat.descriptive.moment.Variance();
        sampleVariance=sd.evaluate(y);
        if (!(sampleVariance>0) || !Double.isFinite(sampleVariance))
            throw new VariantScoreAnalysis.Unavailable("The complete-case trait has zero or nonfinite variance");
        var ordinary=new QRDecomposition(x).getSolver().solve(new ArrayRealVector(y,false));
        double[] ordinaryResidual=raw(ordinary.toArray());
        if (sd.evaluate(ordinaryResidual)<sampleVariance*1e-24)
            throw new VariantScoreAnalysis.Unavailable("The covariates explain the complete phenotype to numerical precision; no estimable residual variation");
        var spectral=new EigenDecomposition(new Array2DRowRealMatrix(relationship,false));
        eigen=spectral.getRealEigenvalues();
        int clipped=0;
        for (int i=0;i<n;i++) if (eigen[i]<LIMIT) {eigen[i]=LIMIT;clipped++;}
        if (clipped>0) warnings.add("Raised "+clipped+" additive relationship eigenvalues below 1e-8 to 1e-8 as in GenABEL polylik_eigen.");
        vectors=spectral.getV();
        rotatedX=spectral.getVT().multiply(x);
        rotatedY=spectral.getVT().operate(y);
    }

    Fit fit(Double fixed) throws IOException {
        if (fixed!=null && (fixed<0 || fixed>1 || !Double.isFinite(fixed)))
            throw new IOException("--fix-h2 must be finite and in [0,1]");
        if (fixed!=null && (fixed<LIMIT || fixed>1-LIMIT)) {
            warnings.add("The original likelihood penalizes this fixed h2. Returning its OLS initialization and post-fit residuals, not a likelihood-optimized fit.");
            double[] beta=new QRDecomposition(x).getSolver().solve(new ArrayRealVector(y,false)).toArray();
            double v=new org.apache.commons.math3.stat.descriptive.moment.Variance().evaluate(raw(beta));
            if (!(v>sampleVariance*1e-24)) throw new VariantScoreAnalysis.Unavailable("No residual variance after accounting for covariates");
            return new Fit(fixed,v,objective(fixed,v,beta),beta);
        }
        if (fixed!=null) return profile(fixed);
        int intervals=64;
        Fit[] points=new Fit[intervals+1];
        Fit best=null;
        double largest=Double.NEGATIVE_INFINITY;
        for (int i=0;i<=intervals;i++) {
            double h=i==intervals?1-LIMIT:LIMIT+(1-2*LIMIT)*i/intervals;
            points[i]=profile(h);
            if (best==null || points[i].minimum<best.minimum) best=points[i];
            largest=Math.max(largest,points[i].minimum);
        }
        if (largest-best.minimum<=Math.max(1e-10,64*Math.ulp(best.minimum)))
            throw new VariantScoreAnalysis.Unavailable("Heritability is not identifiable on the supplied relationship matrix and phenotype; provide --fix-h2 for a conditional fit");
        for (int i=0;i<=intervals;i++) {
            if (i>0 && points[i].minimum>points[i-1].minimum || i<intervals && points[i].minimum>points[i+1].minimum) continue;
            var optimum=new BrentOptimizer(1e-12,1e-13).optimize(new MaxEval(180),
                    new UnivariateObjectiveFunction(h->profile(h).minimum),GoalType.MINIMIZE,
                    new SearchInterval(points[Math.max(0,i-1)].h,points[Math.min(intervals,i+1)].h));
            Fit trial=profile(optimum.getPoint());
            if (trial.minimum<best.minimum) best=trial;
        }
        if (best.h<=2*LIMIT || best.h>=1-2*LIMIT) warnings.add("Maximum likelihood is at the permitted heritability boundary. Original nlm can stop at a different nearby point.");
        return best;
    }

    private double scale(double h,int i) {return (1-h)+h*eigen[i];}
    private Fit profile(double h) {
        double[][] weighted=new double[n][p];
        double[] target=new double[n];
        double logDet=0;
        for (int i=0;i<n;i++) {
            double d=scale(h,i),w=1/Math.sqrt(d);
            logDet+=Math.log(d); target[i]=rotatedY[i]*w;
            for (int j=0;j<p;j++) weighted[i][j]=rotatedX.getEntry(i,j)*w;
        }
        RealMatrix wx=new Array2DRowRealMatrix(weighted,false);
        var wy=new ArrayRealVector(target,false);
        var beta=new QRDecomposition(wx).getSolver().solve(wy);
        var r=wy.subtract(wx.operate(beta));
        double sum=r.dotProduct(r);
        double variance=Math.max(sum/n,1e-6*sampleVariance);
        return new Fit(h,variance,logDet+n*Math.log(variance)+sum/variance,beta.toArray());
    }

    private double objective(double h,double variance,double[] beta) {
        double[] residual=vectors.preMultiply(raw(beta)); double value=0;
        for (int i=0;i<n;i++) {
            double d=variance*scale(h,i);
            value+=Math.log(d)+residual[i]*residual[i]/d;
        }
        return value;
    }

    private double[] raw(double[] beta) {
        double[] fitted=x.operate(beta), residual=new double[n];
        for (int i=0;i<n;i++) residual[i]=y[i]-fitted[i];
        return residual;
    }

    Residuals residuals(Fit f) {
        double[] raw=raw(f.beta), r=vectors.preMultiply(raw);
        double[] environmental=new double[n], whitened=new double[n];
        double sumInverse=0;
        for (int i=0;i<n;i++) {
            double d=scale(f.h,i);
            environmental[i]=(1-f.h)*r[i]/d;
            whitened[i]=r[i]/Math.sqrt(f.variance*d);
            sumInverse+=1/d;
        }
        environmental=vectors.operate(environmental);
        double fi=(1-(1-f.h)*sumInverse/n)/(f.h*f.variance);
        double[] plus=vectors.operate(whitened);
        if (Double.isFinite(fi) && fi>0) for (int i=0;i<n;i++) plus[i]/=Math.sqrt(fi);
        else {
            warnings.add("The GRAMMAR+ scale is undefined for this fit; grresidualY is NaN.");
            Arrays.fill(plus,Double.NaN);
        }
        return new Residuals(raw,environmental,plus);
    }
    RealMatrix inverse(Fit f) {
        double[] inv=new double[n];
        for (int i=0;i<n;i++) inv[i]=1/(f.variance*scale(f.h,i));
        return vectors.multiply(new DiagonalMatrix(inv)).multiply(vectors.transpose());
    }
}
