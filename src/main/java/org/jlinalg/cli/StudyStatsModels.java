/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import jdistlib.ChiSquare;
import static org.jlinalg.cli.StudyStatsTests.*;

/** Nested score comparisons with an identical, fixed observation set and an intercept. */
final class StudyStatsModels {
    private StudyStatsModels() {}

    private record Fit(double logLik, double[] fitted, double[] beta, double rss, double auc, double se) {}

    private static RealVector solve(RealMatrix x, RealVector y) throws IOException {
        var qr=new QRDecomposition(x);
        var r=qr.getR();
        for (int j=0;j<x.getColumnDimension();j++)
            if (Math.abs(r.getEntry(j,j)) <= 1e-10*x.getColumnVector(j).getNorm())
                throw new IOException("Rank-deficient model. Check predictors for constant or dependent columns");
        return qr.getSolver().solve(y);
    }

    private static Fit gaussian(RealMatrix x, RealVector y) throws IOException {
        RealVector beta=solve(x,y), fitted=x.operate(beta), e=y.subtract(fitted);
        double rss=e.dotProduct(e);
        int n=y.getDimension();
        if (!(rss>0 && Double.isFinite(rss))) throw new IOException("Undefined residual variance. Check for a perfect fit");
        double ll=-0.5*n*(Math.log(2*Math.PI)+1+Math.log(rss/n));
        return new Fit(ll,fitted.toArray(),beta.toArray(),rss,Double.NaN,Double.NaN);
    }

    private static double logisticLogLik(RealVector y, RealVector eta) {
        var total=new DoubleSummaryStatistics();
        for (int i=0;i<y.getDimension();i++) {
            double x=eta.getEntry(i)*(y.getEntry(i)==1 ? -1 : 1);
            total.accept(-Math.max(x,0)-Math.log1p(Math.exp(-Math.abs(x))));
        }
        return total.getSum();
    }

    private static double expit(double v) {
        double e=Math.exp(-Math.abs(v));
        return v>=0 ? 1/(1+e) : e/(1+e);
    }

    private static Fit logistic(RealMatrix x,RealVector y) throws IOException {
        int n=y.getDimension(),p=x.getColumnDimension(),cases=0;
        for (double v : y.toArray()) {
            if (v!=0 && v!=1) throw new IOException("Use 0 or 1 for each binomial observation");
            cases+=(int)v;
        }
        if (cases==0 || cases==n) throw new IOException("The binomial model requires both outcomes");
        RealVector beta=new ArrayRealVector(p);
        beta.setEntry(0,Math.log(cases/(double)(n-cases)));
        RealVector eta=x.operate(beta);
        double ll=logisticLogLik(y,eta);
        for (int step=0;step<80;step++) {
            RealMatrix wx=x.copy();
            RealVector r=new ArrayRealVector(n);
            for (int i=0;i<n;i++) {
                double mu=expit(eta.getEntry(i));
                double weight=Math.sqrt(mu*(1-mu));
                if (weight==0) throw new IOException("A fitted probability reached a boundary. Check for separation");
                r.setEntry(i,(y.getEntry(i)-mu)/weight);
                for (int j=0;j<p;j++) wx.multiplyEntry(i,j,weight);
            }
            var delta=solve(wx,r);
            double scale=1;
            RealVector next;
            double value;
            do {
                next=beta.add(delta.mapMultiply(scale));
                value=logisticLogLik(y,x.operate(next));
                if (value>=ll-1e-12) break;
                scale/=2;
            } while (scale>1e-10);
            if (!(scale>1e-10 && Double.isFinite(value))) break;
            beta=next;
            eta=x.operate(beta);
            ll=value;
            if (x.operate(delta).getLInfNorm()<1e-8) {
                double[] fitted=Arrays.stream(eta.toArray()).map(StudyStatsModels::expit).toArray();
                double[] ranks=ranks(fitted,"average");
                double u=-0.5*cases*(cases+1.0);
                for (int i=0;i<n;i++) if (y.getEntry(i)==1) u+=ranks[i];
                double auc=u/((double)cases*(n-cases));
                return new Fit(ll,fitted,beta.toArray(),Double.NaN,auc,seAuc(auc,cases,n-cases));
            }
        }
        throw new IOException("Logistic fit did not converge. Check for separation or collinearity");
    }

    static void compare(StudyStatsTable t,Path dir,List<String> warnings) throws IOException {
        String family=t.options().getOrDefault("family","gaussian");
        boolean gaussian=family.equals("gaussian");
        if (!gaussian && !family.equals("binomial")) throw new IOException("Choose gaussian or binomial");
        int n=t.rows(),p=t.names().size(),k=StudyStatsTable.names(t.options().get("add")).size();
        if (n<=p) throw new IOException("Need more observations than coefficients including the intercept");
        var names=new ArrayList<String>();
        names.add("(Intercept)");
        names.addAll(t.names().subList(k+1,p));
        names.addAll(t.names().subList(1,k+1));
        var x=new Array2DRowRealMatrix(n,p);
        x.setColumnVector(0,new ArrayRealVector(n,1));
        for (int j=1;j<p;j++) x.setColumn(j,t.columns().get(names.get(j)));
        var y=new ArrayRealVector(t.column(0));
        var red=x.getSubMatrix(0,n-1,0,p-k-1);
        double mean=Arrays.stream(t.column(0)).average().orElseThrow();
        double tss=Arrays.stream(t.column(0)).map(z -> (z-mean)*(z-mean)).sum();
        if (!(tss>0 && Double.isFinite(tss))) throw new IOException("Check outcome variance");
        Fit full=gaussian ? gaussian(x,y) : logistic(x,y);
        Fit base=gaussian ? gaussian(red,y) : logistic(red,y);
        double lr=2*(full.logLik-base.logLik);
        if (!Double.isFinite(lr) || lr < -1e-8) throw new IOException("Unstable likelihood comparison. Check predictor scales");
        lr=Math.max(0,lr);
        if (t.options().containsKey("nested-f")) {
            double delta=Math.max(0,base.rss-full.rss);
            double f=delta/k/(full.rss/(n-p));
            if (!Double.isFinite(f)) throw new IOException("Nonfinite F statistic. Check predictor scales and residual variance");
            try (var a=t.writer(dir,"anova.tsv","n","rss_reduced","rss_full","df_num","df_den","F","p_f")) {
                a.printRecord(n,base.rss,full.rss,k,n-p,f,jdistlib.F.cumulative(f,k,n-p,false,false));
            }
            warnings.add("The nested F test is in anova.tsv. The likelihood-ratio P value in results.tsv uses a different reference distribution.");
        }
        if (!gaussian) warnings.add("AUC describes the fitted observations. Interpret as validation only when the analysis design supports this.");
        try (var results=t.writer(dir,"results.tsv","family","n","logLik_reduced","logLik_full","df","lr","p",
                        "r2_reduced","r2_full","partial_r2","adjusted_partial_r2","auc_reduced","se_reduced","auc_full","se_full");
             var fits=t.writer(dir,"fitted.tsv","row","reduced","full");
             var coefficients=t.writer(dir,"coefficients.tsv","term","reduced","full")) {
            results.printRecord(family,n,base.logLik,full.logLik,k,lr,ChiSquare.cumulative(lr,k,false,false),
                    gaussian ? 1-base.rss/tss : "NA",gaussian ? 1-full.rss/tss : "NA",
                    gaussian ? 1-full.rss/base.rss : "NA",gaussian ? 1-(full.rss/base.rss)*(n-p+k)/(n-p) : "NA",
                    gaussian ? "NA" : base.auc,gaussian ? "NA" : base.se,
                    gaussian ? "NA" : full.auc,gaussian ? "NA" : full.se);
            for (int i=0;i<n;i++) fits.printRecord(i+1,base.fitted[i],full.fitted[i]);
            for (int j=0;j<p;j++) coefficients.printRecord(names.get(j),j<p-k?base.beta[j]:"NA",full.beta[j]);
        }
    }
}
