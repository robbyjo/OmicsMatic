/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;
import jdistlib.F;

/** Cell-means REML with a shared random intercept per block. The analytic
 * curvature is for the profiled variance ratio. All matrices are cell sized. */
final class RandomInterceptFit {
    record Test(double statistic, double numerator, double denominator, double p, double scale) {}
    final Lme4Native.Fit fit;
    final RealMatrix covariance;
    final String method;
    private final int residualDf, legacyDf;
    private final VisitKenwardRoger kr;
    private final RealMatrix slope;
    private final double curvature;

    RandomInterceptFit(double[] y, int[] cell, int[] group, int p, int groups, int strata,
                       String requested, boolean allowBoundary, List<String> warnings) throws IOException {
        int n=y.length;
        residualDf=n-p;
        legacyDf=residualDf-(groups-strata);
        if (n!=cell.length || n!=group.length || p<2 || groups<=strata || legacyDf<1)
            throw new IOException("Need residual and block degrees of freedom. Check replication and missing cells");
        double[][] x=new double[n][p];
        double[] weight=new double[n];
        double[] size=new double[groups];
        double[][] freq=new double[groups][p];
        var ids=new ArrayList<String>();
        for (int i=0;i<n;i++) {
            x[i][cell[i]]=1;
            freq[group[i]][cell[i]]++;
            size[group[i]]++;
            weight[i]=1;
            ids.add(Integer.toString(group[i]));
        }
        if (Arrays.stream(size).anyMatch(v->v==0))
            throw new IOException("Empty subject in the fitted observations");
        var data=new Lme4Data(y,x,weight,new double[n],ids,List.of(),"subject",new int[n],n,0,0);
        fit=Lme4Gaussian.fit(data,true,false,warnings);
        double variance=fit.residualVariance();
        if (!(variance>0 && Double.isFinite(variance)) || !Double.isFinite(fit.groupVariance()))
            throw new IOException("Undefined fitted variances. Check the design and response");
        if (fit.singular()) {
            if (!allowBoundary && !requested.equals("legacy"))
                throw new IOException("Singular random intercept. Review subject IDs and replication. "
                        +"Use --boundary legacy only if a design-based df fallback is justified");
            warnings.add("WARNING. The random intercept is at or near zero. Using legacy degrees of freedom. Review the model.");
            method="legacy";
        } else method=requested;
        if (method.equals("kenward-roger")) {
            kr=new VisitKenwardRoger(x,group,variance,fit.groupVariance());
            covariance=kr.covariance();
            curvature=Double.NaN;
            slope=null;
            return;
        }
        kr=null;
        if (!method.equals("satterthwaite") && !method.equals("legacy"))
            throw new IOException("Use --df satterthwaite, kenward-roger or legacy");
        double ratio=fit.groupVariance()/variance;
        double[] residual=new double[groups];
        double[][] a=new double[p][p], d=new double[p][p], e=new double[p][p];
        for (int i=0;i<n;i++) {
            a[cell[i]][cell[i]]++;
            residual[group[i]]+=y[i]-fit.beta()[cell[i]];
        }
        double rss1=0,rss2=0,det2=0;
        double[] cross=new double[p];
        // Derivatives of V^-1 in units of residual variance. The contribution
        // of a block of size m is I - lambda * 11' / (1 + lambda*m).
        for (int g=0;g<groups;g++) {
            double inv=1/(1+ratio*size[g]), v=size[g]*inv;
            double r=residual[g]*inv;
            rss1-=r*r;
            rss2+=2*v*r*r;
            det2-=v*v;
            for (int j=0;j<p;j++) {
                double f=freq[g][j];
                if (f==0) continue;
                cross[j]-=f*inv*r;
                for (int k=0;k<p;k++) {
                    double w=f*freq[g][k]*inv;
                    a[j][k]-=ratio*w;
                    d[j][k]-=w*inv;
                    e[j][k]+=2*w*inv*v;
                }
            }
        }
        var k=new CholeskyDecomposition(new Array2DRowRealMatrix(a,false),1e-10,1e-13)
                .getSolver().getInverse();
        covariance=k.scalarMultiply(variance);
        if (method.equals("legacy")) {
            curvature=Double.NaN;
            slope=null;
            return;
        }
        var kd=k.multiply(new Array2DRowRealMatrix(d,false));
        var v=new ArrayRealVector(cross,false);
        rss2-=2*v.dotProduct(k.operate(v));
        double rss=variance*residualDf;
        det2+=k.multiply(new Array2DRowRealMatrix(e,false)).getTrace()-kd.multiply(kd).getTrace();
        double ratioSlope=rss1/rss;
        curvature=residualDf*(rss2/rss-ratioSlope*ratioSlope)+det2;
        if (!(curvature>0 && Double.isFinite(curvature)))
            throw new IOException("Undefined REML curvature. Check the random intercept and replication");
        slope=covariance.scalarMultiply(ratioSlope).subtract(kd.multiply(covariance));
    }

    private static double quad(RealMatrix c, double[] r) {
        var a=new ArrayRealVector(r,false);
        return a.dotProduct(c.operate(a));
    }

    double variance(double[] r) { return quad(covariance,r); }
    double estimate(double[] r) {
        double value=0;
        for (int i=0;i<r.length;i++) value+=r[i]*fit.beta()[i];
        return value;
    }
    double degrees(double[] r) {
        if (kr!=null) return kr.test(new double[][]{r},fit.beta()).df();
        if (slope==null) return legacyDf;
        double derivative=quad(slope,r)/variance(r);
        return 1/(1.0/residualDf+derivative*derivative/curvature);
    }

    // Fai–Cornelius aggregation as in lmerTest::contestMD. The supplied
    // hypothesis matrix must be full row rank. No dropped directions.
    Test test(double[][] rows) {
        int q=rows.length;
        double f,df,scale=1;
        if (kr!=null) {
            var result=kr.test(rows,fit.beta());
            f=result.statistic();
            df=result.df();
            scale=result.scale();
        } else if (q==1) {
            double val=estimate(rows[0]);
            f=val*val/variance(rows[0]);
            df=degrees(rows[0]);
        } else {
            var l=new Array2DRowRealMatrix(rows,false);
            var m=l.multiply(covariance).multiply(l.transpose());
            var eig=new EigenDecomposition(m.add(m.transpose()).scalarMultiply(0.5));
            var directions=eig.getVT().multiply(l);
            double total=0,sum=0,minimum=Double.POSITIVE_INFINITY,maximum=0,dfSum=0;
            for (int i=0;i<q;i++) {
                if (!(eig.getRealEigenvalue(i)>Math.sqrt(Math.ulp(1.0))*eig.getRealEigenvalue(0)))
                    throw new IllegalArgumentException("Unresolved omnibus contrast rank");
                double[] row=directions.getRow(i);
                double delta=estimate(row), d=degrees(row);
                total+=delta*delta/eig.getRealEigenvalue(i);
                minimum=Math.min(minimum,d);
                maximum=Math.max(maximum,d);
                dfSum+=d;
                if (d>2) sum+=1/(d-2);
            }
            f=total/q;
            df=maximum-minimum<1e-8 ? dfSum/q : minimum<=2 ? 2 : 2+q/sum;
        }
        double prob=F.cumulative(f,q,df,false,false);
        if (!(Double.isFinite(df) && df>0 && Double.isFinite(f) && f>=0 && prob>=0 && prob<=1))
            throw new IllegalArgumentException("Invalid mixed-model statistic or degrees of freedom");
        return new Test(f,q,df,prob,scale);
    }
}
