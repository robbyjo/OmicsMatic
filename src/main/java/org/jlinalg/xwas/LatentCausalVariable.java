/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.xwas;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.distribution.TDistribution;

/** Latent causal variable inference on position-sorted, aligned summary statistics. */
public final class LatentCausalVariable {
    private LatentCausalVariable() {}

    public record Options(int blocks, boolean estimateTraitIntercepts, boolean estimateCrossIntercept,
                          double n1, double n2, double overlapIntercept, double significanceThreshold) {
        public Options {
            if (blocks < 3) throw new IllegalArgumentException("At least three jackknife blocks are required");
            if (!(n1 > 0 && n2 > 0 && significanceThreshold > 0) || !Double.isFinite(n1)
                    || !Double.isFinite(n2) || !Double.isFinite(overlapIntercept) || !Double.isFinite(significanceThreshold))
                throw new IllegalArgumentException("Invalid sample sizes, overlap intercept or significance threshold");
        }
        public static Options defaults() { return new Options(100,true,true,1,1,0,Integer.MAX_VALUE); }
    }
    public record Block(int firstOmitted, int endOmitted, double rho, double cumulant31, double cumulant13,
                        double scale1, double scale2, double intercept1, double intercept2, double intercept12) {}
    public record Grid(double gcp, double statistic, double likelihood, double posteriorMass) {}
    public record Result(double zscore, double pGcpZero, double gcp, double gcpSe, double rho, double rhoSe,
                         double pPlusOne, double pMinusOne, double h2Z1, double h2Z2,
                         List<Block> blocks, List<Grid> grid, List<String> warnings) {}

    // Weighted sufficient statistics for three regressions and two mixed fourth moments.
    private static final int W=0, L=1, LL=2, XX=3, YY=4, XY=5, LXX=6, LYY=7, LXY=8,
            XXXY=9, XYYY=10, RAW_XX=11, RAW_YY=12, SIZE=13;
    private static final class Totals {
        final double[] sums = new double[SIZE];
        final double[] correction = new double[SIZE];
        void add(int i, double value) {
            double adjusted=value-correction[i];
            double next=sums[i]+adjusted;
            correction[i]=(next-sums[i])-adjusted;
            sums[i]=next;
        }
        void collect(double ld, double x, double y, double w) {
            double xx=x*x, yy=y*y, xy=x*y, wl=w*ld;
            add(W,w); add(L,wl); add(LL,wl*ld);
            add(XX,w*xx); add(YY,w*yy); add(XY,w*xy);
            add(LXX,wl*xx); add(LYY,wl*yy); add(LXY,wl*xy);
            add(XXXY,w*xx*xy); add(XYYY,w*yy*xy);
            add(RAW_XX,xx); add(RAW_YY,yy);
        }
        void addTotals(Totals t) { for (int i=0; i<SIZE; i++) add(i,t.sums[i]); }
    }
    /** Null weights select 1 / max(1, LD score). Arrays must have identical length. */
    public static Result fit(double[] ld, double[] z1, double[] z2, double[] weights, Options options) {
        int n=ld.length, blocks=options.blocks();
        if (z1.length!=n || z2.length!=n || weights!=null && weights.length!=n || n<blocks)
            throw new IllegalArgumentException("Input lengths must match and each block needs at least one SNP");
        int width=n/blocks;
        Totals[] pieces=new Totals[blocks];
        Arrays.setAll(pieces,i -> new Totals());
        double max1=0, max2=0;
        for (int i=0; i<n; i++) {
            double w=weight(weights,ld,i);
            if (!Double.isFinite(ld[i]) || !Double.isFinite(z1[i]) || !Double.isFinite(z2[i])
                    || !Double.isFinite(w) || w<0)
                throw new IllegalArgumentException("Nonfinite input or negative weight at row "+(i+1));
            pieces[Math.min(i/width,blocks-1)].collect(ld[i],z1[i],z2[i],w);
            max1=Math.max(max1,z1[i]*z1[i]); max2=Math.max(max2,z2[i]*z2[i]);
        }
        var fits=new ArrayList<Block>(blocks);
        for (int b=0; b<blocks; b++) {
            int first=b*width, end=(b==blocks-1 ? n : first+width);
            Totals rest=new Totals();
            for (int k=0; k<blocks; k++) if (k!=b) rest.addTotals(pieces[k]);
            double[] v=rest.sums;
            double cut1=options.significanceThreshold()*(v[RAW_XX]/(n-end+first));
            double cut2=options.significanceThreshold()*(v[RAW_YY]/(n-end+first));
            double[] a={1/options.n1(),1/options.n2(),options.overlapIntercept()};
            if (options.estimateTraitIntercepts() || options.estimateCrossIntercept()) {
                if (cut1>max1 && cut2>max2) {
                    if (options.estimateTraitIntercepts()) {
                        a[0]=intercept(v[W],v[L],v[LL],v[XX],v[LXX],b);
                        a[1]=intercept(v[W],v[L],v[LL],v[YY],v[LYY],b);
                    }
                    if (options.estimateCrossIntercept()) a[2]=intercept(v[W],v[L],v[LL],v[XY],v[LXY],b);
                } else {
                    var subsets=new Totals[]{new Totals(),new Totals(),new Totals()};
                    for (int i=0; i<n; i++) {
                        if (i==first) i=end;
                        if (i>=n) break;
                        double x=z1[i], y=z2[i], xx=x*x, yy=y*y, w=weight(weights,ld,i);
                        if (options.estimateTraitIntercepts() && xx<=cut1) addRegression(subsets[0],ld[i],xx,w);
                        if (options.estimateTraitIntercepts() && yy<=cut2) addRegression(subsets[1],ld[i],yy,w);
                        if (options.estimateCrossIntercept() && xx<cut1 && yy<cut2) addRegression(subsets[2],ld[i],x*y,w);
                    }
                    for (int j=0; j<3; j++) if (j==2 ? options.estimateCrossIntercept() : options.estimateTraitIntercepts()) {
                        double[] s=subsets[j].sums;
                        a[j]=intercept(s[W],s[L],s[LL],s[XY],s[LXY],b);
                    }
                }
            }
            double h1=(v[LXX]-a[0]*v[L])/v[LL], h2=(v[LYY]-a[1]*v[L])/v[LL];
            double rho=(v[LXY]-a[2]*v[L])/v[LL]/Math.sqrt(h1*h2);
            double vx=v[XX]/v[W]-a[0], vy=v[YY]/v[W]-a[1], sx=Math.sqrt(vx), sy=Math.sqrt(vy);
            double cross=v[XY]/v[W];
            double c31=(v[XXXY]/v[W]-3*a[0]*cross-3*a[2]*vx)/(vx*sx*sy)-3*rho;
            double c13=(v[XYYY]/v[W]-3*a[1]*cross-3*a[2]*vy)/(vy*sy*sx)-3*rho;
            if (!Double.isFinite(rho) || !Double.isFinite(c31) || !Double.isFinite(c13) || rho==0)
                throw new IllegalArgumentException("Undefined LCV moment in leave-out block "+(b+1)
                        +". Check effect alignment, LD scores, intercepts and heritability.");
            fits.add(new Block(first,end,rho,c31,c13,sx,sy,a[0],a[1],a[2]));
        }
        return infer(fits);
    }
    private static double weight(double[] w,double[] ld,int i) {return w==null ? 1/Math.max(1,ld[i]) : w[i];}
    private static void addRegression(Totals t,double l,double response,double w) {
        double wl=w*l;
        t.add(W,w); t.add(L,wl); t.add(LL,wl*l); t.add(XY,w*response); t.add(LXY,wl*response);
    }
    private static double intercept(double w,double l,double ll,double y,double ly,int block) {
        double det=ll*w-l*l, norm=Math.max(w+Math.abs(l),ll+Math.abs(l));
        if (!(det>0) || det<=Math.ulp(1.0)*norm*norm)
            throw new IllegalArgumentException("Singular LD-score regression in leave-out block "+(block+1)
                    +". Check retained LD variation and the significance threshold.");
        return (ll*y-l*ly)/det;
    }
    private record Sample(double mean,double sd) {}
    private static Sample summary(double[] values) {
        double mean=Arrays.stream(values).average().orElseThrow(), squares=0;
        for (double v:values) squares+=(v-mean)*(v-mean);
        return new Sample(mean,Math.sqrt(squares/(values.length-1)));
    }
    private static double scaledRatio(Sample s,double scale) {return s.mean()/s.sd()/scale;}
    private static Result infer(List<Block> fits) {
        int b=fits.size();
        double scale=Math.sqrt(b+1.0);
        Sample r=summary(fits.stream().mapToDouble(Block::rho).toArray());
        double rhoSe=r.sd()*scale, sign=Math.signum(r.mean());
        var dist=new TDistribution(b-2);
        double[] values=new double[b], tests=new double[201], mass=new double[201];
        double total=0, firstMoment=0, secondMoment=0;
        for (int g=0; g<=200; g++) {
            double p=(g-100)/100.0;
            for (int i=0; i<b; i++) {
                Block f=fits.get(i);
                double magnitude=Math.abs(f.rho()), factor=Math.pow(magnitude,-p);
                double left=f.cumulant31()/factor, right=f.cumulant13()*factor;
                values[i]=(left-right)/Math.max(1/magnitude,Math.hypot(left,right));
            }
            tests[g]=scaledRatio(summary(values),scale);
            mass[g]=dist.density(tests[g]);
            total+=mass[g]; firstMoment+=p*mass[g]; secondMoment+=p*p*mass[g];
        }
        if (!(total>0) || !Double.isFinite(total) || !Double.isFinite(tests[100]))
            throw new IllegalArgumentException("Undefined LCV posterior or zero jackknife variation. Inspect signed effects, blocks and LD scores.");
        var grid=new ArrayList<Grid>(201);
        for (int i=0; i<201; i++) grid.add(new Grid((i-100)/100.0,tests[i],mass[i],mass[i]/total));
        double gcp=firstMoment/total, se=Math.sqrt(Math.max(0,secondMoment/total-gcp*gcp));
        double z=sign*tests[100], p0=2*new TDistribution(b-1).cumulativeProbability(-Math.abs(z));
        double z1=scaledRatio(summary(fits.stream().mapToDouble(Block::scale1).toArray()),scale);
        double z2=scaledRatio(summary(fits.stream().mapToDouble(Block::scale2).toArray()),scale);
        var warnings=new ArrayList<String>();
        if (Math.min(z1,z2)<4) warnings.add("Very noisy heritability (Z < 4). False positive results are possible.");
        else if (Math.min(z1,z2)<7) warnings.add("Borderline noisy heritability (Z < 7). Interpret GCP with caution.");
        if (Math.abs(r.mean()/rhoSe)<2) warnings.add("Weak genetic correlation (|rho/SE| < 2). The GCP test can be conservative.");
        return new Result(z,p0,gcp,se,r.mean(),rhoSe,dist.cumulativeProbability(sign*tests[200]),
                dist.cumulativeProbability(-sign*tests[0]),z1,z2,List.copyOf(fits),List.copyOf(grid),List.copyOf(warnings));
    }
}
