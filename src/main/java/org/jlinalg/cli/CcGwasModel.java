/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Normal;

/** Two-disorder prediction and sampling covariance on the balanced observed scale. */
final class CcGwasModel {
    static final double OLS_CUTOFF = 5e-8, EXACT_CUTOFF = 1e-4;
    record Estimate(double beta, double se, double z, double p) {}
    record Weights(String label, double a, double b) {
        double effect(double betaA, double betaB) { return a * betaA + b * betaB; }
        Estimate apply(double ba, double bb, double sa, double sb, double rho) {
            double x = a * sa, y = b * sb;
            double se = Math.sqrt(x*x + y*y + 2*rho*x*y);
            double beta = effect(ba,bb);
            double z = beta/se;
            return new Estimate(beta,se,z,2*Normal.cumulative(-Math.abs(z),0,1,true,false));
        }
    }
    final List<Weights> weights;
    final Map<String,Double> components;
    final double rho;
    private CcGwasModel(List<Weights> weights, Map<String,Double> components, double rho) {
        this.weights=weights; this.components=components; this.rho=rho;
    }
    static Weights exact(String label, double ka, double kb) { return new Weights(label,1-ka,kb-1); }
    static boolean nominal(double ols, double exact) { return ols < OLS_CUTOFF && exact < EXACT_CUTOFF; }
    static double observed(double k, double liability) {
        double cutoff=Normal.quantile(k,0,1,true,false);
        double density=Normal.density(cutoff,0,1,false);
        double scale=.5*density/(k*(1-k));
        return liability*scale*scale;
    }
    static double viaOdds(double odds,double f) {
        double c=(1-odds)*.25, b=(1+odds)*.5, a=f*(1-f)*(1-odds);
        double slope=-2*c/(b+Math.sqrt(b*b-4*a*c));
        return 2*slope*Math.sqrt(2*f*(1-f));
    }
    static double parse(String s,String key) throws IOException {
        try {
            double x=Double.parseDouble(s);
            if (Double.isFinite(x)) return x;
        } catch (RuntimeException ignored) { }
        throw new IOException("Supply a finite number for "+key+" (received "+s+")");
    }
    private static double value(Map<String,String> p,String key) throws IOException { return parse(p.get(key),key); }
    private static double optional(Map<String,String> p,String key,double fallback) throws IOException {
        String s=p.get(key); return s==null || "NA".equals(s) ? fallback : parse(s,key);
    }
    static double prevalence(double x,String key) throws IOException {
        if (!(x>0 && x<1)) throw new IOException(key+" must be a population fraction strictly between 0 and 1");
        return x;
    }
    static CcGwasModel fit(Map<String,String> p,double errA,double errB,List<String> warnings) throws IOException {
        if (!"false".equalsIgnoreCase(p.getOrDefault("subtype_data","false")))
            throw new IOException("Use the original implementation for subtype_data; native analyze requires two ordinary disorders");
        double ka=prevalence(value(p,"K_A1A0"),"K_A1A0"), kb=prevalence(value(p,"K_B1B0"),"K_B1B0");
        double al=prevalence(optional(p,"K_A1A0_low",ka),"K_A1A0_low"), ah=prevalence(optional(p,"K_A1A0_high",ka),"K_A1A0_high");
        double bl=prevalence(optional(p,"K_B1B0_low",kb),"K_B1B0_low"), bh=prevalence(optional(p,"K_B1B0_high",kb),"K_B1B0_high");
        if (al>ka || ka>ah || bl>kb || kb>bh) throw new IOException("Prevalence bounds must enclose each nominal value");
        double ha=value(p,"h2l_A1A0"), hb=value(p,"h2l_B1B0"), m=value(p,"m"), rg=value(p,"rg_A1A0_B1B0");
        if (ha<0 || ha>1 || hb<0 || hb>1 || ha+hb==0 || m<=0 || rg< -1 || rg>.8)
            throw new IOException("Require positive m, liability heritabilities in [0,1] with a nonzero signal, and genetic correlation in [-1,0.8]");
        double na1=value(p,"N_A1"), na0=value(p,"N_A0"), nb1=value(p,"N_B1"), nb0=value(p,"N_B0");
        if (Math.min(Math.min(na1,na0),Math.min(nb1,nb0))<=0) throw new IOException("Case and control counts must be positive");
        double overlap=optional(p,"N_overlap_A0B0",Double.NaN), intercept=optional(p,"intercept_A1A0_B1B0",Double.NaN);
        if (overlap<0 || overlap>Math.min(na0,nb0)) throw new IOException("Shared controls must fit within both control counts");
        double theory=overlap/(na0*nb0*Math.sqrt((1/na0+1/na1)*(1/nb0+1/nb1)));
        double rho=Math.rint(10000*Math.min(intercept,theory))/10000;
        if (Double.isNaN(rho)) {
            rho=0; warnings.add("A missing LDSC intercept or shared-control count gives zero error correlation in CC-GWAS. Supply both for an overlap correction.");
        }
        if (Math.abs(rho)>=1) throw new IOException("The resulting error correlation must be strictly between -1 and 1");
        double va=observed(ka,ha)/m, vb=observed(kb,hb)/m, cov=rg*Math.sqrt(va*vb);
        double targetA=(1-ka)*va-(1-kb)*cov, targetB=(1-ka)*cov-(1-kb)*vb;
        double aa=va+errA, bb=vb+errB, ab=cov+rho*Math.sqrt(errA*errB), det=aa*bb-ab*ab;
        if (!(det>0 && Double.isFinite(det))) throw new IOException("Singular or nonfinite predictor covariance");
        var ols=new Weights("OLS",(bb*targetA-ab*targetB)/det,(aa*targetB-ab*targetA)/det);
        var weights=List.of(ols,exact("Exact",ka,kb),exact("Exact_ll",al,bl),exact("Exact_lh",al,bh),exact("Exact_hl",ah,bl),exact("Exact_hh",ah,bh));
        Map<String,Double> values=new LinkedHashMap<>();
        values.put("mean_variance_A",errA); values.put("mean_variance_B",errB);
        values.put("theoretical_error_correlation",theory); values.put("error_correlation",rho);
        values.put("causal_covariance",cov); values.put("Fst_A1A0",va); values.put("Fst_B1B0",vb);
        for (int a=0;a<=1;a++) for (int b=0;b<=1;b++) {
            double x=a-ka,y=b-kb;
            values.put("Fst_A"+a+"B"+b,x*x*va+y*y*vb-2*x*y*cov);
        }
        return new CcGwasModel(weights,values,rho);
    }
}
