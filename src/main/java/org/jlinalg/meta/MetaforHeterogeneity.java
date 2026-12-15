/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.meta;

import java.util.List;
import java.util.Locale;
import java.util.Set;
import jdistlib.ChiSquare;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;

/** Q-profile intervals as in metafor 4.6-0 confint.rma.uni(type="QP"). */
public final class MetaforHeterogeneity {
    private MetaforHeterogeneity() {}

    public record Interval(String quantity,double estimate,double ciLower,double ciUpper) {}
    public record Result(List<Interval> intervals, boolean emptySet, String lowerSign, String upperSign) {}

    /** Pass the data and moderator matrix used to generate fit. Level is a percentage. */
    public static Result profile(double[] yi,double[] vi,double[][] mods,MetaforUnivariate.Result fit,
                                 String method,double level) {
        if (method==null || !Set.of("REML","ML","DL","PM").contains(method.toUpperCase(Locale.ROOT)))
            throw new IllegalArgumentException("Q-profile requires an estimated random-effects model");
        if (fit==null || yi==null || vi==null || yi.length!=fit.k() || yi.length!=vi.length
                || yi.length<=fit.p() || !(level>0 && level<100))
            throw new IllegalArgumentException("Q-profile requires matching data, residual df and 0 < level < 100");
        int k=yi.length, p=fit.p(), df=k-p;
        if (mods==null ? p!=1 : mods.length!=k)
            throw new IllegalArgumentException("Q-profile moderator dimensions differ from fit");
        double[] x=new double[Math.multiplyExact(k,p)];
        for (int i=0;i<k;i++) {
            if (!(vi[i]>0) || !Double.isFinite(vi[i]) || !Double.isFinite(yi[i]))
                throw new IllegalArgumentException("Q-profile requires finite effects and finite positive variances");
            x[i*p]=1;
            if (mods!=null) {
                if (mods[i]==null || mods[i].length!=p-1)
                    throw new IllegalArgumentException("Q-profile moderator width differs from fit");
                for (int j=1;j<p;j++) {
                    double v=mods[i][j-1];
                    if (!Double.isFinite(v)) throw new IllegalArgumentException("Nonfinite Q-profile moderator");
                    x[i*p+j]=v;
                }
            }
        }
        try (BackendContext context=BackendContext.select(BackendPolicy.CPU)) {
            ComputeBackend backend=context.backend();
            MetaMath.Data data=new MetaMath.Data(yi,vi);
            MetaMath.Fit common=MetaforUnivariate.inverseVariance(data,x,p,0,backend);
            double trace=MetaforUnivariate.residualTrace(x,p,common);
            if (p==1 && k==2 && Math.max(vi[0],vi[1])/Math.min(vi[0],vi[1])>=1e7)
                trace=MetaforUnivariate.originalProjection(yi,vi).trace();
            double typicalVariance=df/trace;
            double cap=Math.max(100,fit.tau2()*10);
            double q0=fit.qe(), qCap=MetaforUnivariate.profileQ(data,x,p,cap,backend);
            double tail=(1-level/100)/2;
            double small=ChiSquare.quantile(tail,df,true,false), large=ChiSquare.quantile(tail,df,false,false);
            boolean empty=q0<small;
            String lowerSign="", upperSign="";
            double lower=0, upper=0;
            if (empty) {
                lowerSign="<"; upperSign="<";
            } else if (qCap>large) {
                lower=cap; upper=cap;
                lowerSign=">"; upperSign=">";
            } else {
                if (qCap>small) {
                    upper=cap; upperSign=">";
                } else {
                    upper=MetaforUnivariate.qRoot(data,x,p,small,cap,q0-small,qCap-small,1000,backend);
                }
                if (q0>=large)
                    lower=MetaforUnivariate.qRoot(data,x,p,large,cap,q0-large,qCap-large,1000,backend);
            }
            return new Result(List.of(new Interval("tau2",fit.tau2(),lower,upper),
                new Interval("tau",Math.sqrt(fit.tau2()),Math.sqrt(lower),Math.sqrt(upper)),
                new Interval("I2",fit.i2(),100*lower/(typicalVariance+lower),100*upper/(typicalVariance+upper)),
                new Interval("H2",fit.h2(),1+lower/typicalVariance,1+upper/typicalVariance)),empty,lowerSign,upperSign);
        }
    }
}
