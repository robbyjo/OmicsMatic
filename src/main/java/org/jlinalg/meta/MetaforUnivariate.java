/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.meta;

import java.util.Arrays;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.Locale;
import java.util.Set;
import jdistlib.ChiSquare;
import jdistlib.F;
import jdistlib.Normal;
import jdistlib.T;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.internal.LeastSquaresSolver;

/** Univariate rma with an intercept and optional numeric moderator columns. */
public final class MetaforUnivariate {
    private MetaforUnivariate() {}

    public record Result(double[] beta, double[] se, double[] statistic, double[] pValue,
                         double[] ciLower, double[] ciUpper, double[] covariance, double[] weightsPercent,
                         int k, int p, double tau2, double qe, double qep, double i2, double h2,
                         double qm, double qmp) {}

    /** Complete finite observations with positive sampling variances. Level is a percentage. */
    public static Result fit(double[] yi, double[] vi, double[][] moderators, double[] weights,
                             String method, String test, double level) {
        if (yi == null || vi == null || yi.length == 0 || yi.length != vi.length)
            throw new IllegalArgumentException("Supply matching nonempty effects and sampling variances");
        int k = yi.length;
        if (moderators != null && (moderators.length != k || moderators[0] == null))
            throw new IllegalArgumentException("Moderator rows must match observations");
        if (weights != null && weights.length != k)
            throw new IllegalArgumentException("Weight rows must match observations");
        method = method == null ? "REML" : method.toUpperCase(Locale.ROOT);
        test = test == null ? "z" : test.toLowerCase(Locale.ROOT);
        if (!Set.of("FE","EE","CE","DL","ML","REML","PM").contains(method)
                || !Set.of("z","t","knha").contains(test) || !(level > 0 && level < 100))
            throw new IllegalArgumentException("Invalid univariate method, test, or confidence percentage");
        int p = 1 + (moderators == null ? 0 : moderators[0].length);
        boolean fixed = Set.of("FE","EE","CE").contains(method);
        if (k < p || (!fixed && k == p && k > 1))
            throw new IllegalArgumentException("Too few observations to estimate the model parameters");
        double[] x = new double[Math.multiplyExact(k,p)];
        for (int i=0;i<k;i++) {
            if (!Double.isFinite(yi[i]) || !Double.isFinite(vi[i]) || vi[i] <= 0)
                throw new IllegalArgumentException("Effects and strictly positive sampling variances must be finite");
            if (weights != null && (!Double.isFinite(weights[i]) || weights[i] < 0))
                throw new IllegalArgumentException("User weights must be finite and nonnegative");
            x[i*p] = 1;
            if (moderators != null) {
                if (moderators[i] == null || moderators[i].length != p-1)
                    throw new IllegalArgumentException("Inconsistent moderator width");
                for (int j=1;j<p;j++) {
                    double v = moderators[i][j-1];
                    if (!Double.isFinite(v)) throw new IllegalArgumentException("Moderator must be finite");
                    x[i*p+j] = v;
                }
            }
        }
        try (BackendContext context = BackendContext.select(BackendPolicy.CPU)) {
            ComputeBackend backend = context.backend();
            MetaMath.Data data = new MetaMath.Data(yi,vi);
            MetaMath.Fit common = inverseVariance(data,x,p,0,backend);
            int df = k-p;
            double trace = df == 0 ? 0 : residualTrace(x,p,common);
            OriginalProjection twoStudy = null;
            if (p==1 && k==2 && Math.max(vi[0],vi[1])/Math.min(vi[0],vi[1])>=1e7) {
                twoStudy=originalProjection(yi,vi);
                trace=twoStudy.trace();
            }
            double tau = fixed || df == 0 ? 0 : switch (method) {
                case "DL" -> Math.max(0,(common.qe()-df)/trace);
                case "PM" -> pauleMandel(data,x,p,common,backend);
                default -> fisherScoring(data,x,p,method.equals("REML"),common,backend);
            };
            MetaMath.Fit inverse = tau == 0 ? common : inverseVariance(data,x,p,tau,backend);
            double[] beta = inverse.beta(), cov = inverse.covariance().clone();
            double[] coefficientWeights = inverse.weights();
            if (weights != null) {
                coefficientWeights = relativeWeights(weights);
                LeastSquaresSolver.Solution f = wls(yi,x,p,coefficientWeights,backend);
                beta = f.coefficients();
                cov = customCovariance(x,p,coefficientWeights,vi,tau,f.unscaledCovariance());
            }
            double qe = twoStudy != null ? twoStudy.qe() : (df == 0 ? 0 : common.qe());
            double qep = df == 0 ? 1 : ChiSquare.cumulative(qe,df,false,false);
            double vt = df == 0 ? 0 : df / trace;
            double i2 = 0, h2 = 1;
            if (df > 0) {
                i2 = fixed ? (qe > df ? 100*(1-df/qe) : 0) : 100*tau/(vt+tau);
                h2 = fixed ? qe/df : 1+tau/vt;
            }
            if (k == 1) test = "z";
            if (test.equals("knha")) {
                double scale = inverse.qe() <= Math.ulp(1.0) ? 0 : inverse.qe()/df;
                for (int j=0;j<cov.length;j++) cov[j] *= scale;
            }
            boolean tTest = !test.equals("z");
            double[] se = new double[p], statistic = new double[p], probability = new double[p];
            double[] lower = new double[p], upper = new double[p];
            double tail = (1-level/100)/2;
            double critical = tTest ? (df == 0 ? Double.NaN : T.quantile(tail,df,false,false))
                                    : Normal.quantile(tail,0,1,false,false);
            for (int j=0;j<p;j++) {
                se[j] = Math.sqrt(cov[j*p+j]);
                statistic[j] = beta[j]/se[j];
                double z = Math.abs(statistic[j]);
                probability[j] = tTest ? (df==0 ? Double.NaN : 2*T.cumulative(z,df,false,false))
                                       : 2*Normal.cumulative(z,0,1,false,false);
                lower[j] = beta[j]-critical*se[j];
                upper[j] = beta[j]+critical*se[j];
            }
            int m = p==1 ? 1 : p-1;
            double qm = omnibus(beta,cov,p,m,backend);
            if (tTest) qm /= m;
            double qmp = tTest ? (df==0 ? Double.NaN : F.cumulative(qm,m,df,false,false))
                               : ChiSquare.cumulative(qm,m,false,false);
            double[] percent = MetaAnalysis.normalize(coefficientWeights);
            for (int i=0;i<k;i++) percent[i] *= 100;
            return new Result(beta,se,statistic,probability,lower,upper,cov,percent,
                k,p,tau,qe,qep,i2,h2,qm,qmp);
        }
    }
    private static double[] relativeWeights(double[] weights) {
        double largest = Arrays.stream(weights).max().orElse(0);
        if (largest == 0) throw new IllegalArgumentException("At least one user weight must be positive");
        double[] scaled = weights.clone();
        for (int i=0;i<scaled.length;i++) scaled[i] /= largest;
        return scaled;
    }

    // At the release's extreme variance-ratio warning threshold, reporting QE
    // from the rounded original projector matters. .invcalc() uses R's
    // Householder QR solve against the identity, then tcrossprod(). Computing
    // just the reciprocal weight sum changes some published-cohort diagnostics.
    record OriginalProjection(double trace,double qe) {}
    static OriginalProjection originalProjection(double[] effects,double[] variances) {
        double w0=1/variances[0], w1=1/variances[1];
        BigDecimal a=new BigDecimal(Math.sqrt(w0)), b=new BigDecimal(Math.sqrt(w1));
        double norm=a.multiply(a).add(b.multiply(b)).sqrt(MathContext.DECIMAL128).doubleValue();
        double first=1+a.doubleValue()*(1/norm), second=b.doubleValue()*(1/norm);
        double inv0=(1-first)/(-norm), inv1=second/norm;
        double cov=inv0*inv0+inv1*inv1;
        double p00=w0-w0*cov*w0, p01=-w0*cov*w1;
        double p10=-w1*cov*w0, p11=w1-w1*cov*w1;
        double center=(effects[0]+effects[1])/2;
        double y0=effects[0]-center, y1=effects[1]-center;
        double qe=(y0*p00+y1*p10)*y0+(y0*p01+y1*p11)*y1;
        return new OriginalProjection(p00+p11,Math.max(0,qe));
    }

    private static LeastSquaresSolver.Solution wls(double[] y,double[] x,int p,double[] weights,ComputeBackend backend) {
        double[] ax=x.clone(), ay=y.clone();
        for (int i=0;i<y.length;i++) {
            double root=Math.sqrt(weights[i]);
            ay[i] *= root;
            for (int j=0;j<p;j++) ax[i*p+j] *= root;
        }
        return LeastSquaresSolver.solve(ax,ay,y.length,p,false,backend);
    }

    static MetaMath.Fit inverseVariance(MetaMath.Data d,double[] x,int p,double tau,ComputeBackend backend) {
        if (p == 1 && d.effects().length == 2) {
            double v0 = d.variances()[0]+tau, v1 = d.variances()[1]+tau;
            double sum = v0+v1;
            double weight0 = v1/sum, weight1 = v0/sum;
            double difference = d.effects()[0]-d.effects()[1];
            double qe = difference*difference/sum;
            double estimate = weight0*d.effects()[0]+weight1*d.effects()[1];
            double variance = v0 <= v1 ? v0*weight0 : v1*weight1;
            return new MetaMath.Fit(new double[]{estimate},new double[]{variance},
                new double[]{1/v0,1/v1},qe,Math.log(sum)+qe+Math.log(2*Math.PI));
        }
        if (d.effects().length>p) return MetaMath.fit(d,x,p,tau,backend);
        double[] w = Arrays.stream(d.variances()).map(v -> 1/(v+tau)).toArray();
        LeastSquaresSolver.Solution f=wls(d.effects(),x,p,w,backend);
        return new MetaMath.Fit(f.coefficients(),f.unscaledCovariance(),w,0,Double.NaN);
    }

    private static double[] breadTimesRow(double[] cov,double[] x,int offset,int p) {
        double[] v=new double[p];
        for (int j=0;j<p;j++)
            for (int l=0;l<p;l++) v[j] += cov[j*p+l]*x[offset+l];
        return v;
    }

    private static double[] customCovariance(double[] x,int p,double[] a,double[] vi,double tau,double[] bread) {
        double[] cov=new double[p*p];
        for (int i=0;i<a.length;i++) {
            double[] v=breadTimesRow(bread,x,i*p,p);
            double variance=a[i]*a[i]*(vi[i]+tau);
            for (int j=0;j<p;j++)
                for (int l=0;l<p;l++) cov[j*p+l] += variance*v[j]*v[l];
        }
        return cov;
    }

    // P = W - W X (X' W X)^-1 X' W. Its traces require only p-by-p storage.
    private record Projection(double trace,double squaredTrace) {}
    static double residualTrace(double[] x,int p,MetaMath.Fit f) {
        if (p == 1 && f.weights().length == 2) return 2/(1/f.weights()[0]+1/f.weights()[1]);
        return projection(x,p,f,false).trace();
    }

    static double profileQ(MetaMath.Data d,double[] x,int p,double tau,ComputeBackend backend) {
        if (p==1 && d.effects().length==2) {
            double v0=d.variances()[0]+tau, v1=d.variances()[1]+tau;
            if (Math.max(v0,v1)/Math.min(v0,v1)>=1e7)
                return originalProjection(d.effects(),new double[]{v0,v1}).qe();
        }
        return inverseVariance(d,x,p,tau,backend).qe();
    }
    private static Projection projection(double[] x,int p,MetaMath.Fit f,boolean needSquare) {
        double[] weights=f.weights(), moment=new double[p*p];
        double trace=0, square=0;
        for (int i=0;i<weights.length;i++) {
            double[] v=breadTimesRow(f.covariance(),x,i*p,p);
            double w=weights[i], h=w*dot(x,i*p,v);
            trace += w*(1-h);
            if (needSquare) {
                square += w*w*(1-2*h);
                for (int j=0;j<p;j++)
                    for (int l=0;l<p;l++) moment[j*p+l] += w*w*v[j]*x[i*p+l];
            }
        }
        if (needSquare)
            for (int j=0;j<p;j++)
                for (int l=0;l<p;l++) square += moment[j*p+l]*moment[l*p+j];
        if (!(trace>0) || (needSquare && !(square>0)))
            throw new ArithmeticException("Singular residual projection in heterogeneity calculation");
        return new Projection(trace,square);
    }

    private static double dot(double[] x,int offset,double[] b) {
        double result=0;
        for (int j=0;j<b.length;j++) result += x[offset+j]*b[j];
        return result;
    }

    private static double fisherScoring(MetaMath.Data d,double[] x,int p,boolean reml,MetaMath.Fit fixed,
                                        ComputeBackend backend) {
        int n=d.effects().length;
        // For two studies the residual space is exactly their single contrast.
        // This avoids subtracting nearly identical weighted normal equations.
        if (n == 2 && p == 1 && reml) {
            double difference = d.effects()[0]-d.effects()[1];
            return Math.max(0,(difference*difference-d.variances()[0]-d.variances()[1])/2);
        }
        double[] unit=new double[n];
        Arrays.fill(unit,1);
        LeastSquaresSolver.Solution ols=wls(d.effects(),x,p,unit,backend);
        double he=0;
        for (int i=0;i<n;i++) {
            double residual=d.effects()[i]-dot(x,i*p,ols.coefficients());
            double leverage=dot(x,i*p,breadTimesRow(ols.unscaledCovariance(),x,i*p,p));
            he += residual*residual-(1-leverage)*d.variances()[i];
        }
        double tau=Math.max(0,he/(n-p));
        for (int iteration=1;iteration<=100;iteration++) {
            MetaMath.Fit f=inverseVariance(d,x,p,tau,backend);
            double weightedResidualSquares=0,sum=0,sumSquared=0;
            for (int i=0;i<n;i++) {
                double w=f.weights()[i], residual=w*(d.effects()[i]-dot(x,i*p,f.beta()));
                weightedResidualSquares += residual*residual;
                sum += w;
                sumSquared += w*w;
            }
            Projection pr=reml ? projection(x,p,f,true) : new Projection(sum,sumSquared);
            double step=(weightedResidualSquares-pr.trace())/pr.squaredTrace();
            if (!Double.isFinite(step)) throw new ArithmeticException("Nonfinite heterogeneity scoring step");
            if (tau==0 && step<0) step=0;
            while (tau+step<0) step*=0.5;
            double next=tau+step;
            if (Math.abs(next-tau)<=1e-5) {
                if (next>1e-5) {
                    MetaMath.Fit last=inverseVariance(d,x,p,next,backend);
                    double difference=reml ? last.restrictedObjective()-fixed.restrictedObjective()
                        : last.qe()-fixed.qe()+Arrays.stream(d.variances()).map(v->Math.log1p(next/v)).sum();
                    if (difference/2>Math.pow(Math.ulp(1.0),0.25)) return 0;
                }
                return next;
            }
            tau=next;
        }
        throw new ArithmeticException("Fisher scoring did not converge after 100 iterations");
    }

    private static double median(double[] values) {
        double[] ordered=values.clone();
        Arrays.sort(ordered);
        int m=ordered.length/2;
        return ordered.length%2==1 ? ordered[m] : ordered[m-1]/2+ordered[m]/2;
    }

    private static double pauleMandel(MetaMath.Data d,double[] x,int p,MetaMath.Fit fixed,ComputeBackend backend) {
        int df=d.effects().length-p;
        if (fixed.qe()<=df) return 0;
        double med=median(d.effects());
        double[] dev=Arrays.stream(d.effects()).map(v->Math.abs(v-med)).toArray();
        double mad=1.4826*median(dev);
        double hi=Math.max(100,10*mad*mad);
        double valueAtHi = inverseVariance(d,x,p,hi,backend).qe()-df;
        if (valueAtHi>0)
            throw new ArithmeticException("Paule-Mandel root exceeds metafor's default tau2.max");
        if (valueAtHi == 0) return hi;
        return qRoot(d,x,p,df,hi,fixed.qe()-df,valueAtHi,100,backend);
    }

    // R stats/src/zeroin.c (GPL): rma.uni uses the endpoint returned by this
    // stopping rule. A more tightly converged root can change reported I².
    static double qRoot(MetaMath.Data d,double[] x,int p,double target,double hi,
                        double atLow,double atHigh,int maximumIterations,ComputeBackend backend) {
        if (atLow==0) return 0;
        if (atHigh==0) return hi;
        double previous=0, best=hi, bracket=0;
        double fPrevious=atLow, fBest=atHigh, fBracket=atLow;
        double tolerance=Math.pow(Math.ulp(1.0),0.25);
        for (int iteration=0; iteration<=maximumIterations; iteration++) {
            double previousStep=best-previous;
            if (Math.abs(fBracket)<Math.abs(fBest)) {
                previous=best; fPrevious=fBest;
                best=bracket; fBest=fBracket;
                bracket=previous; fBracket=fPrevious;
            }
            double minimumStep=2*Math.ulp(1.0)*Math.abs(best)+tolerance/2;
            double width=bracket-best;
            double step=width/2;
            if (Math.abs(step)<=minimumStep || fBest==0) return best;
            if (Math.abs(previousStep)>=minimumStep && Math.abs(fPrevious)>Math.abs(fBest)) {
                double ratio=fBest/fPrevious, numerator, denominator;
                if (previous==bracket) {
                    numerator=width*ratio;
                    denominator=1-ratio;
                } else {
                    double v=fPrevious/fBracket, u=fBest/fBracket;
                    numerator=ratio*(width*v*(v-u)-(best-previous)*(u-1));
                    denominator=(v-1)*(u-1)*(ratio-1);
                }
                if (numerator>0) denominator=-denominator;
                numerator=Math.abs(numerator);
                if (numerator<0.75*width*denominator-Math.abs(minimumStep*denominator)/2
                        && numerator<Math.abs(previousStep*denominator)/2)
                    step=numerator/denominator;
            }
            if (Math.abs(step)<minimumStep) step=step>0 ? minimumStep : -minimumStep;
            previous=best; fPrevious=fBest;
            best+=step;
            fBest=profileQ(d,x,p,best,backend)-target;
            if (Math.signum(fBest)==Math.signum(fBracket)) {
                bracket=previous; fBracket=fPrevious;
            }
        }
        throw new ArithmeticException("Heterogeneity Q root did not converge");
    }

    private static double omnibus(double[] beta,double[] covariance,int p,int m,ComputeBackend backend) {
        double[] block=new double[m*m], values=Arrays.copyOfRange(beta,p-m,p);
        for (int i=0;i<m;i++) {
            System.arraycopy(covariance,(p-m+i)*p+p-m,block,i*m,m);
            if (!(block[i*m+i]>0)) return Double.NaN;
        }
        double[] solved=backend.dpotrf(block,m).solve(values);
        return dot(solved,0,values);
    }
}
