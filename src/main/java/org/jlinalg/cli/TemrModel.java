/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import jdistlib.ChiSquare;
import jdistlib.T;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.stat.correlation.PearsonsCorrelation;

/** Conditional Gaussian inference for independent harmonized instruments (Hou et al., AJHG 2025). */
final class TemrModel {
    enum Convention { PAPER, PACKAGE }
    record Estimate(double beta,double se,double t,double p) {}
    record Population(Estimate ivw,Estimate egger,Estimate intercept,String selected,double effect) {}
    record Ratio(double value,double variance,double scale) {}
    record Fit(double beta,double se,double lr,double p,double logP,String status) {
        static Fit unavailable(String reason) { return new Fit(Double.NaN,Double.NaN,Double.NaN,Double.NaN,Double.NaN,reason); }
    }
    record Conditional(double adjusted,double sd,int rank) {}
    static final Estimate NA=new Estimate(Double.NaN,Double.NaN,Double.NaN,Double.NaN);
    private final TemrData data;
    private final Convention convention;
    final Population[] populations;
    final Ratio[][] ratios;
    final double[][] rho;
    final Conditional[][] contributions;
    final Fit[] fits;

    TemrModel(TemrData data,Convention convention,boolean testPleiotropy) {
        this.data=data;this.convention=convention;
        int n=data.snps().size(),k=data.populations().size();
        populations=new Population[k];ratios=new Ratio[n][k];
        for (int j=0;j<k;j++) {
            populations[j]=regress(j,testPleiotropy);
            for (int i=0;i<n;i++) {
                var row=data.rows()[i][j];
                var pop=populations[j];
                double ratio=switch(pop.selected()) {
                    case "IVW" -> row.y()/row.x();
                    case "EGGER" -> convention==Convention.PAPER ? pop.egger().beta() : pop.intercept().beta();
                    default -> Double.NaN;
                };
                double sd=Math.hypot(row.sy()/row.x(),ratio*(row.sx()/row.x()));
                double variance=sd*sd;
                ratios[i][j]=new Ratio(ratio,variance,convention==Convention.PAPER ? sd : variance);
            }
        }
        rho=data.rho()!=null ? data.rho() : estimateCorrelations();
        contributions=new Conditional[k-1][n];fits=new Fit[k-1];
        for (int target=0;target<k-1;target++) fits[target]=fit(target);
    }

    private Population regress(int pop,boolean test) {
        double minSe=Double.POSITIVE_INFINITY,xs=0,ys=0;
        for (var variant:data.rows()) {
            var r=variant[pop];minSe=Math.min(minSe,r.sy());xs=Math.max(xs,Math.abs(r.x()));ys=Math.max(ys,Math.abs(r.y()));
        }
        if (ys==0) ys=1;
        double sumW=0,sumX=0,sumY=0,xx=0,xy=0;
        for (var variant:data.rows()) {
            var r=variant[pop];double w=square(minSe/r.sy()),x=r.x()/xs,y=r.y()/ys;
            sumW+=w;sumX+=w*x;sumY+=w*y;xx+=w*x*x;xy+=w*x*y;
        }
        double mx=sumX/sumW,my=sumY/sumW,centerXX=0,centerXY=0;
        double ivwSlope=xy/xx,ivwSse=0;
        for (var variant:data.rows()) {
            var r=variant[pop];double w=square(minSe/r.sy()),x=r.x()/xs,y=r.y()/ys;
            centerXX+=w*square(x-mx);centerXY+=w*(x-mx)*(y-my);
            ivwSse+=w*square(y-ivwSlope*x);
        }
        int df=data.snps().size()-1;
        var ivw=coefficient(ivwSlope*ys/xs,Math.sqrt(ivwSse/df/xx)*ys/xs,df);
        Estimate egger=NA,intercept=NA;
        if (centerXX>1e-14*xx) {
            double slope=centerXY/centerXX,alpha=my-mx*slope,sse=0;
            for (var variant:data.rows()) {
                var r=variant[pop];
                sse+=square(minSe/r.sy())*square(r.y()/ys-alpha-slope*(r.x()/xs));
            }
            double sigma=df>1 ? Math.sqrt(sse/(df-1)) : Double.NaN;
            egger=coefficient(slope*ys/xs,sigma/Math.sqrt(centerXX)*ys/xs,df-1);
            intercept=coefficient(alpha*ys,sigma*Math.hypot(1/Math.sqrt(sumW),mx/Math.sqrt(centerXX))*ys,df-1);
        }
        String selected=!test ? "IVW" : !Double.isFinite(intercept.p()) ? "UNAVAILABLE" : intercept.p()<.05 ? "EGGER" : "IVW";
        double effect=selected.equals("IVW") ? ivw.beta() : selected.equals("EGGER") ? egger.beta() : Double.NaN;
        return new Population(ivw,egger,intercept,selected,effect);
    }
    private static double square(double x) {return x*x;}
    private static Estimate coefficient(double value,double se,int df) {
        double t=value/se;
        double p=df>0 && !Double.isNaN(t) ? 2*T.cumulative(Math.abs(t),df,false,false) : Double.NaN;
        return new Estimate(value,se,t,p);
    }
    private double[][] estimateCorrelations() {
        int k=populations.length,n=data.snps().size();
        double[][] z=new double[k][n],corr=new double[k][k];
        var pearson=new PearsonsCorrelation();
        for (int j=0;j<k;j++) {
            for (int i=0;i<n;i++) z[j][i]=ratios[i][j].value()/ratios[i][j].scale();
            for (int a=0;a<=j;a++) {
                double r=pearson.correlation(z[j],z[a]);
                corr[a][j]=r;corr[j][a]=r;
            }
        }
        return corr;
    }

    private Fit fit(int target) {
        if (data.rhoDecimals()>=0 && data.minRhoEigenvalue()<=TemrData.roundingBound(populations.length,data.rhoDecimals())+1e-12*populations.length)
            return Fit.unavailable("RHO_RANK_UNRESOLVED_AT_DECLARED_PRECISION");
        for (Population pop:populations) if (!Double.isFinite(pop.effect()))
            return Fit.unavailable("UNDEFINED_POPULATION_FIT");
        for (double[] row:rho) for (double value:row) if (!Double.isFinite(value))
            return Fit.unavailable("UNDEFINED_CORRELATION");
        int n=ratios.length;
        double lowest=Double.POSITIVE_INFINITY;
        for (int i=0;i<n;i++) {
            try {
                Conditional c=conditional(target,i);
                contributions[target][i]=c;
                lowest=Math.min(lowest,c.sd());
            } catch (ArithmeticException ex) {
                return Fit.unavailable(ex.getMessage()+" at "+data.snps().get(i));
            }
        }
        double weights=0,weighted=0;
        for (Conditional c:contributions[target]) {
            double w=square(lowest/c.sd());
            weights+=w;weighted+=w*c.adjusted();
        }
        double beta=weighted/weights,se=lowest/Math.sqrt(weights);
        if (!Double.isFinite(beta) || !(se>0) || !Double.isFinite(se)) return Fit.unavailable("NONFINITE_LIKELIHOOD");
        double lr=square(beta/se);
        return new Fit(beta,se,lr,ChiSquare.cumulative(lr,1,false,false),ChiSquare.cumulative(lr,1,false,true),"OK");
    }

    // Conditional moments of one target, conditioning on all other population ratios.
    private Conditional conditional(int target,int i) {
        int k=populations.length,m=k-1;
        var index=new int[m];
        for (int j=0,a=0;j<k;j++) if (j!=target) index[a++]=j;
        double[] scale=new double[k];double max=0;
        for (int j=0;j<k;j++) {
            scale[j]=ratios[i][j].scale();
            if (!(scale[j]>0) || !Double.isFinite(scale[j])) throw new ArithmeticException("INVALID_WALD_SCALE");
            max=Math.max(max,scale[j]);
        }
        // Paper: factor the covariance as D R D. Standardizing the auxiliary residuals
        // makes the numerical rank depend only on the correlations. The original package
        // instead applies MASS::ginv to the scaled covariance with a relative cutoff.
        boolean paper = convention==Convention.PAPER;
        if (!paper) for (int j=0;j<k;j++) scale[j]/=max;
        double[][] aux=new double[m][m];double[] cross=new double[m],diff=new double[m];
        for (int a=0;a<m;a++) {
            int j=index[a];
            cross[a]=paper ? rho[j][target] : scale[j]*rho[j][target];
            diff[a]=ratios[i][j].value()-populations[j].effect();
            if (paper) diff[a]/=scale[j];
            for (int b=0;b<m;b++) {
                int h=index[b];
                aux[a][b]=paper ? rho[j][h] : scale[j]*scale[h]*rho[j][h];
            }
        }
        var svd=new SingularValueDecomposition(new Array2DRowRealMatrix(aux,false));
        double[] singular=svd.getSingularValues();
        // Package 0.1.0 uses MASS::ginv with sqrt(machine epsilon) as its relative cutoff.
        double cutoff=singular[0]*(convention==Convention.PACKAGE ? Math.sqrt(Math.ulp(1.0)) : m*Math.ulp(1.0));
        double conditionalFraction=1,shift=0;
        var left=svd.getU();var right=svd.getV();int rank=0;
        for (int a=0;a<m;a++) if (singular[a]>cutoff) {
            rank++;
            double crossV=0,crossU=0,diffU=0;
            for (int b=0;b<m;b++) {
                crossV+=cross[b]*right.getEntry(b,a);
                crossU+=cross[b]*left.getEntry(b,a);diffU+=diff[b]*left.getEntry(b,a);
            }
            conditionalFraction-=crossV*crossU/singular[a];
            shift+=crossV*diffU/singular[a];
        }
        if (convention==Convention.PAPER && rank<m) throw new ArithmeticException("SINGULAR_AUXILIARY_COVARIANCE");
        if (!(conditionalFraction>32*k*Math.ulp(1.0))) throw new ArithmeticException("NONPOSITIVE_CONDITIONAL_VARIANCE");
        double adjusted=ratios[i][target].value()-scale[target]*shift;
        double sd=ratios[i][target].scale()*Math.sqrt(conditionalFraction);
        if (!Double.isFinite(adjusted) || !(sd>0) || !Double.isFinite(sd)) throw new ArithmeticException("NONFINITE_CONDITIONAL_MOMENT");
        return new Conditional(adjusted,sd,rank);
    }
}
