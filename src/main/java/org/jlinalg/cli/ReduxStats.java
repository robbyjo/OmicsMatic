/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import jdistlib.T;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.ols.Ols;
import org.jlinalg.ols.OlsOptions;

/** r2redux single models, paired scores and nested two-versus-one comparisons. */
final class ReduxStats {
    private ReduxStats() {}

    record Model(double rsq, double variance, double lrt, double p, double lower, double upper) {}
    record Difference(double first, double second, double varFirst, double varSecond, double variance,
                      double delta, double p, double lower, double upper, double nested, double lrt) {}
    record Pair(Difference squared, Difference signed) {}

    private static double sq(double v) { return v*v; }
    private static double chi(double statistic, int df) {
        return statistic<=0 ? 1 : ChiSquare.cumulative(statistic,df,false,false);
    }

    // The one-df noncentral chi-square is (Z+sqrt(lambda))^2. Solve for the
    // displacement from sqrt(lambda) so subtracting lambda does not erase precision.
    private static double centeredQuantile(double probability, double lambda) {
        double root = Math.sqrt(lambda);
        double lo = Math.max(-root,-9), hi = 9;
        for (int k=0;k<64;k++) {
            double mid = (lo+hi)/2;
            double cdf = Normal.cumulative(mid,0,1,true,false)
                    - Normal.cumulative(-2*root-mid,0,1,true,false);
            if (cdf < probability) lo=mid;
            else hi=mid;
        }
        double z=(lo+hi)/2;
        return z*(2*root+z)-1;
    }

    static double[] standardize(double[] data) throws IOException {
        if (data.length<2) throw new IOException("At least two observations are required");
        double mean=0;
        for (int i=0;i<data.length;i++) mean += (data[i]-mean)/(i+1);
        double[] z = new double[data.length];
        double ss=0;
        for (int i=0;i<z.length;i++) {
            z[i]=data[i]-mean;
            ss+=z[i]*z[i];
        }
        double sd=Math.sqrt(ss/(z.length-1));
        if (!(sd>0 && Double.isFinite(sd))) throw new IOException("Constant or invalid outcome or predictor");
        for (int i=0;i<z.length;i++) z[i]/=sd;
        return z;
    }

    static double correlation(double[] x, double[] y) throws IOException {
        if (x.length!=y.length) throw new IOException("Unequal sample counts");
        double[] a=standardize(x), b=standardize(y);
        double sum=0, correction=0;
        for (int i=0;i<a.length;i++) {
            double term = a[i]*b[i]-correction;
            double next = sum+term;
            correction = (next-sum)-term;
            sum=next;
        }
        return sum/(x.length-1);
    }

    static double pearsonP(double r, int n) {
        return 2*T.cumulative(Math.abs(r)*Math.sqrt((n-2)/(1-r*r)),n-2,false,false);
    }

    static Model fit(double[] y, double[][] columns, int nv) throws IOException {
        int k=columns.length;
        if (k<1 || y.length<=k+1) throw new IOException("Require residual degrees of freedom for this model");
        if (k==1) return model(sq(correlation(y,columns[0])),k,y.length,nv);
        double[] target=standardize(y);
        double[][] x = new double[y.length][k+1];
        for (int i=0;i<y.length;i++) x[i][0]=1;
        for (int j=0;j<k;j++) {
            if (columns[j].length!=y.length) throw new IOException("Unequal model lengths");
            var z=standardize(columns[j]);
            for (int i=0;i<y.length;i++) x[i][j+1]=z[i];
        }
        var fit=Ols.fit(target,x,OlsOptions.defaults(),BackendPolicy.CPU);
        if (fit.rankDeficient()) throw new IOException("Rank-deficient score model");
        double rss=fit.residualSumOfSquares();
        double fitted=0;
        double[] residuals=fit.residuals();
        for (int i=0;i<target.length;i++) fitted+=sq(target[i]-residuals[i]);
        return model(fitted/(fitted+rss),k,y.length,nv);
    }

    private static double variance(double s, int k, int nv) {
        double scale=sq(1-s)/nv;
        return 2*scale*(k*scale+2*s);
    }

    static Model model(double s, int k, int n, int nv) throws IOException {
        if (k>=n-1 || nv<1 || k<1 || !(s>=0 && s<1-1e-14))
            throw new IOException("Require finite R squared below a perfect fit, positive nv and residual degrees of freedom");
        double scale=sq(1-s)/nv;
        double lambda=s/scale;
        // The source uses one df for the noncentral quantiles even for k>1.
        return new Model(s,variance(s,k,nv),chi(-n*Math.log1p(-s),k),chi(lambda,1),
                s+scale*centeredQuantile(.025,lambda),s+scale*centeredQuantile(.975,lambda));
    }

    // Asymptotic covariance of two correlations sharing a variable, before division by nv.
    private static double covariance(double a, double b, double c) {
        return .5*(2*c-a*b)*(1-sq(a)-sq(b)-sq(c))+c*c*c;
    }

    private static Difference ordinary(double a,double b,double v1,double v2,double v,
                                       double nested,double lrt) throws IOException {
        if (!(v>0 && Double.isFinite(v)))
            throw new IOException("Undefined comparison variance. Check duplicate, collinear or zero-effect scores");
        double d=a-b;
        double radius=1.96*Math.sqrt(v);
        return new Difference(a,b,v1,v2,v,d,chi(sq(d)/v,1),d-radius,d+radius,nested,lrt);
    }

    static Pair paired(double[] y,double[] first,double[] second,int nv) throws IOException {
        double a=correlation(y,first), b=correlation(y,second), c=correlation(first,second);
        Model left=model(sq(a),1,y.length,nv), right=model(sq(b),1,y.length,nv);
        if (Math.abs(c)>=1-1e-14) throw new IOException("Collinear scores do not support a paired comparison");
        double x=sq(1-sq(a))/nv, z=sq(1-sq(b))/nv, cov=covariance(a,b,c)/nv;
        double d=sq(a)-sq(b);
        var squared=ordinary(sq(a),sq(b),left.variance,right.variance,4*(sq(a)*x+sq(b)*z-2*a*b*cov),
                chi(nv*d/sq(1-d),1),chi(y.length*(Math.log1p(-sq(b))-Math.log1p(-sq(a))),1));
        var signed=ordinary(a,b,x,z,x+z-2*cov,Double.NaN,Double.NaN);
        return new Pair(squared,signed);
    }

    static Difference nested(double[] y,double[] retained,double[] added,int nv) throws IOException {
        Model full=fit(y,new double[][]{retained,added},nv);
        Model small=fit(y,new double[][]{retained},nv);
        double a=correlation(y,retained), b=correlation(y,added), c=correlation(retained,added);
        double denom=1-c*c;
        double inc=full.rsq-small.rsq;
        if (!(denom>1e-14 && inc>0))
            throw new IOException("Undefined nested comparison. Check collinearity and the incremental effect");
        // Gradient of (b-ac)^2 / (1-c^2) with respect to the three correlations.
        double gb=2*(b-a*c)/denom, ga=-c*gb, gc=-a*gb+.5*c*gb*gb;
        double v=(sq(ga*(1-a*a))+sq(gb*(1-b*b))+sq(gc*(1-c*c))
                + 2*(ga*gb*covariance(a,b,c)+ga*gc*covariance(a,c,b)+gb*gc*covariance(b,c,a)))/nv;
        if (!(v>0 && Double.isFinite(v))) throw new IOException("Undefined nested comparison variance");
        double lambda=nv*inc/sq(1-inc);
        double scale=Math.sqrt(v/(2*(1+2*lambda)));
        double p=chi(lambda,1);
        return new Difference(full.rsq,small.rsq,full.variance,small.variance,v,inc,p,
                inc+scale*centeredQuantile(.025,lambda),inc+scale*centeredQuantile(.975,lambda),
                p,chi(y.length*(Math.log1p(-small.rsq)-Math.log1p(-full.rsq)),1));
    }
}
